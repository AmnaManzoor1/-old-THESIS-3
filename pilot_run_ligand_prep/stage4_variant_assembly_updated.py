"""
Stage 4 -- Ligand Variant Assembly & ID Assignment
Ligand Preparation Pipeline | EXTENDED for full 456-compound library
RUN THIS SCRIPT IN: pymol-env

WHAT CHANGED FROM THE PILOT VERSION (plain language):

The pilot's transform-detection code assumed each functional group
(carboxylic acid, primary amine, pyridine-type N) appeared EXACTLY ONCE
per molecule -- true for all 13 pilot compounds, but false for a lot of
the full 456-compound library. For example:
  - Gallocatechin and other polyphenols have 3-6 phenol groups each.
  - Folic acid has 2 carboxylic acids.
  - Curcumin/Demethoxycurcumin/Bisdemethoxycurcumin each have both a
    phenol AND a central 1,3-diketone CH2 that can lose a proton to form
    a resonance-stabilized enolate.
The old code would have thrown "expected exactly 1 match, got 5" and
crashed on the very first polyphenol it hit.

THE FIX: instead of one function per functional-group TYPE that assumes
a single match, we now find EVERY matching SITE of every known group
(e.g. Gallocatechin -> 5 separate candidate phenol sites, each with its
own atom index), and figure out which SPECIFIC site(s) changed by:
  1. Computing the net charge difference between the parent structure
     and Dimorphite-DL's output (e.g. -2 means "two things got
     deprotonated somewhere").
  2. Trying combinations of that many site-level changes (starting with
     the fewest possible, so a single deprotonated phenol is tried
     before assuming two things changed), across ALL known site types
     -- this naturally covers zwitterions (one deprotonation + one
     protonation cancelling to net charge 0, e.g. Norvaline) exactly
     the same way the pilot code did, but now also covers
     "two things of the same sign changed at once" (e.g. a doubly-
     deprotonated polyphenol), which the pilot's pairwise-only search
     could never have found.
  3. Confirming the resulting structure's canonical SMILES exactly
     matches Dimorphite-DL's target before accepting it.

NEW PATTERNS ADDED (previously only 3: carboxylic acid, primary amine,
pyridine-type N):
  - DEPROTONATE_PHENOL       (aromatic C-OH -> C-O-)
  - DEPROTONATE_THIOL        (R-SH -> R-S-)
  - DEPROTONATE_1_3_DICARBONYL  (the acidic CH2 in a beta-diketone, e.g.
                                  curcumin's central methylene)
  - PROTONATE_ANILINE_N      (aromatic-ring-attached amine, distinct
                               from a pyridine-type ring nitrogen)
These were chosen by scanning all 456 SMILES in Master_Library_Compiled.xlsx
for actual functional groups present (not guessed): phenol -> 63
compounds, carboxylic acid -> 24, 1,3-dicarbonyl -> 5, pyridine-type N ->
9, primary amine -> 2, thiol -> 1. No sulfonic acids, phosphates, or
secondary/tertiary amines were found anywhere in the 456-compound
library, so no patterns were added for those -- adding unused patterns
would just be unvalidated code sitting in the pipeline.

A SAFETY CAP still applies: at most 3 simultaneous site-level changes are
tried (MAX_TOTAL_CHANGES below). If Dimorphite-DL's answer for some
compound needs more than that to reproduce, the compound is NOT guessed
at -- it raises the same "could not reproduce target" error as before and
goes to Manual_Review_Queue, per the frozen spec's failure-handling rule.
Given the physiological pH window (6.4-8.4) is narrow, needing more than
2-3 simultaneous ionization changes within it would be chemically unusual
for this library, but the cap is there as a stated, visible limit rather
than an unstated one.

VALIDATION DONE SO FAR (as an independent cross-check on my end, not a
substitute for your run): tested this logic against Gallocatechin
(2-site phenol deprotonation), Curcumin (phenol + dicarbonyl together,
and dicarbonyl alone), Folic acid (2-site carboxylic acid deprotonation),
Norvaline (zwitterion, to confirm the original pilot behavior still
works), and 1-Pentanethiol (thiol) -- all reproduced correctly. This
does NOT replace running it yourself; please re-run the 13-compound
pilot first (below) as a regression check before moving to the full 456.

NAMING: per your instruction, Ligand_Variant_ID keeps using the FULL
Source_IMPHY_IDs string exactly as the pilot did (e.g.
"Curcuma longa:IMPHY011660_S1_P2", or for merged compounds the full
multi-plant string with its semicolon). Filesystem-unsafe characters
(":", ";", spaces) are handled by sanitize_for_filename() below, applied
ONLY when writing an actual file to disk -- the Ligand_Variant_ID value
stored in the spreadsheet itself is never altered.

OUTPUT: Stage4_Pilot_Ligand_Variants.xlsx (rename appropriately once you
switch COMPOUND_LIST over to the full 456 -- see the note at the bottom).
"""

import itertools
import re

import openpyxl
from rdkit import Chem
from rdkit.Chem import AllChem
from rdkit.Chem.EnumerateStereoisomers import (
    EnumerateStereoisomers,
    StereoEnumerationOptions,
)

MASTER_LIBRARY_PATH = "Master_Library_Compiled.xlsx"
STAGE3_PATH = "Stage3_Pilot_Protonation.xlsx"
OUTPUT_PATH = "Stage4_Pilot_Ligand_Variants.xlsx"

# Keep this as the 13-compound pilot list for the regression check.
# Swap to the full 456 only after the regression check below passes --
# see the note at the very bottom of this file for how to do that.
PILOT_COMPOUNDS = [
    "3-Carene", "alpha-Fenchene", "6-Hydroxycyclohexa-2,4-dien-1-one",
    "p-Mentha-1,5,8-triene", "Allo-Aromadendrene", "alpha-Fenchyl alcohol",
    "D-Glucosamine", "D-Glucuronic Acid", "Tiglic acid", "Nicotinic acid",
    "Norvaline", "D-arabinonic acid", "Salannin",
]

MAX_TOTAL_CHANGES = 3  # safety cap on simultaneous site-level changes tried

# ---------------------------------------------------------------------
# SITE-LEVEL TRANSFORM PRIMITIVES
# Each pattern below finds EVERY matching site in a molecule (not just
# the first one). TARGET_ATOM_POS says which position within the SMARTS
# match tuple is the atom that actually gains/loses the proton -- this
# matters because atoms inside an "(=O)" branch DO count as separate
# positions in the match tuple, which is a real gotcha (it's what broke
# the first version of DEPROTONATE_1_3_DICARBONYL during testing: the
# =O oxygen was targeted instead of the CH2, which produced an invalid
# structure until caught and fixed).
# ---------------------------------------------------------------------

PATTERNS = {
    "DEPROTONATE_CARBOXYLIC_ACID": Chem.MolFromSmarts("[CX3](=O)[OX2H1]"),
    "DEPROTONATE_PHENOL":          Chem.MolFromSmarts("[OX2H][c]"),
    "DEPROTONATE_THIOL":           Chem.MolFromSmarts("[SX2H]"),
    "DEPROTONATE_1_3_DICARBONYL":  Chem.MolFromSmarts("[CX3](=O)[CH2X4][CX3](=O)"),
    "PROTONATE_PRIMARY_AMINE":     Chem.MolFromSmarts("[NX3;H2;!$(NC=O);!$(N=*)]"),
    "PROTONATE_PYRIDINE_N":        Chem.MolFromSmarts("[n;H0]"),
    "PROTONATE_ANILINE_N":         Chem.MolFromSmarts("[NX3;H2,H1;!$(NC=O)][c]"),
}

SIGN = {
    "DEPROTONATE_CARBOXYLIC_ACID": -1,
    "DEPROTONATE_PHENOL": -1,
    "DEPROTONATE_THIOL": -1,
    "DEPROTONATE_1_3_DICARBONYL": -1,
    "PROTONATE_PRIMARY_AMINE": +1,
    "PROTONATE_PYRIDINE_N": +1,
    "PROTONATE_ANILINE_N": +1,
}

TARGET_ATOM_POS = {
    "DEPROTONATE_CARBOXYLIC_ACID": 2,  # [C](=O)[OH]     -> 0=C,1=O(=O),2=O(H)
    "DEPROTONATE_PHENOL": 0,           # [OH][c]         -> 0=O,1=c
    "DEPROTONATE_THIOL": 0,            # [SH]            -> 0=S
    "DEPROTONATE_1_3_DICARBONYL": 2,   # [C](=O)[CH2][C](=O) -> 0=C,1=O(=O),2=CH2,3=C,4=O(=O)
    "PROTONATE_PRIMARY_AMINE": 0,      # [NH2]           -> 0=N
    "PROTONATE_PYRIDINE_N": 0,         # [n;H0]          -> 0=n
    "PROTONATE_ANILINE_N": 0,          # [NH2/NH1][c]    -> 0=N,1=c
}


def _apply_single_site(mol, transform_name, atom_idx):
    """Apply one deprotonation/protonation event at one specific atom,
    leaving every other atom (including other candidate sites) untouched."""
    rw = Chem.RWMol(mol)
    atom = rw.GetAtomWithIdx(atom_idx)
    sign = SIGN[transform_name]
    current_h = atom.GetTotalNumHs()
    atom.SetNoImplicit(True)
    if sign == -1:
        atom.SetNumExplicitHs(max(current_h - 1, 0))
        atom.SetFormalCharge(atom.GetFormalCharge() - 1)
    else:
        atom.SetNumExplicitHs(current_h + 1)
        atom.SetFormalCharge(atom.GetFormalCharge() + 1)
    out = rw.GetMol()
    Chem.SanitizeMol(out)
    return out


def enumerate_candidate_sites(mol):
    """Every matching site of every known pattern -- one entry PER SITE.
    A molecule with 5 phenols and 1 carboxylic acid gets 6 entries."""
    sites = []
    for name, patt in PATTERNS.items():
        pos = TARGET_ATOM_POS[name]
        for match in mol.GetSubstructMatches(patt):
            sites.append((name, match[pos]))
    return sites


def net_formal_charge(mol):
    return sum(a.GetFormalCharge() for a in mol.GetAtoms())


def detect_transform_chain(parent_mol, target_smiles, max_total_changes=MAX_TOTAL_CHANGES):
    """
    Finds which specific site(s) need to change on parent_mol to exactly
    reproduce target_smiles. Searches by total number of sites touched
    (1, then 2, then 3...), restricted at each total to combinations whose
    proton-gain/proton-loss balance matches the required net charge
    change. Returns the chain [(transform_name, atom_idx), ...], or raises
    ValueError -> caller routes this to manual review, no guessing.
    """
    target_mol = Chem.MolFromSmiles(target_smiles)
    target_canon = Chem.MolToSmiles(target_mol)
    parent_canon = Chem.MolToSmiles(parent_mol)

    if target_canon == parent_canon:
        return []

    charge_diff = net_formal_charge(target_mol) - net_formal_charge(parent_mol)

    sites = enumerate_candidate_sites(parent_mol)
    minus_sites = [s for s in sites if SIGN[s[0]] == -1]
    plus_sites = [s for s in sites if SIGN[s[0]] == +1]

    for total in range(1, max_total_changes + 1):
        for k_plus in range(0, total + 1):
            k_minus = total - k_plus
            if k_plus - k_minus != charge_diff:
                continue
            if k_plus > len(plus_sites) or k_minus > len(minus_sites):
                continue
            for plus_combo in itertools.combinations(plus_sites, k_plus):
                for minus_combo in itertools.combinations(minus_sites, k_minus):
                    chain = list(plus_combo) + list(minus_combo)
                    candidate = Chem.Mol(parent_mol)
                    ok = True
                    for name, atom_idx in chain:
                        try:
                            candidate = _apply_single_site(candidate, name, atom_idx)
                        except Exception:
                            ok = False
                            break
                    if ok and Chem.MolToSmiles(candidate) == target_canon:
                        return chain

    raise ValueError(
        f"Could not reproduce target protonation state {target_canon!r} from parent "
        f"{parent_canon!r} using up to {max_total_changes} combined site-level "
        f"transforms from the known pattern library. Needs a new pattern added, "
        f"or exceeds MAX_TOTAL_CHANGES -- flagging for manual review."
    )


def apply_transform_chain(mol, chain):
    out = Chem.Mol(mol)
    for name, atom_idx in chain:
        out = _apply_single_site(out, name, atom_idx)
    return out


def chain_label(chain):
    if not chain:
        return "none"
    return " + ".join(f"{name}@atom{idx}" for name, idx in chain)


# --- Filename sanitization (unchanged in spirit from the pilot, applied
# only to on-disk filenames, never to the Ligand_Variant_ID value itself) ---
_ILLEGAL_FILENAME_CHARS = re.compile(r'[<>:"/\\|?*;]')


def sanitize_for_filename(variant_id):
    return _ILLEGAL_FILENAME_CHARS.sub("_", variant_id).replace(" ", "_")


# ---------------------------------------------------------------------
# I/O (unchanged from pilot script)
# ---------------------------------------------------------------------

MANUAL_STEREO_OVERRIDES = {
    "3-Carene": [
        "CC1=CC[C@@H]2[C@H](C1)C2(C)C",
        "CC1=CC[C@H]2[C@@H](C1)C2(C)C",
    ],
}

EMBED_N_TRIALS = 20
EMBED_MAX_ATTEMPTS_PER_TRIAL = 20
EMBED_SUCCESS_THRESHOLD = 0.5


def generate_stereoisomer_mols(parent_smiles, compound_name=None, max_isomers=16):
    mol = Chem.MolFromSmiles(parent_smiles)
    opts = StereoEnumerationOptions(
        tryEmbedding=False, unique=True, onlyUnassigned=True, maxIsomers=max_isomers,
    )
    candidates = list(EnumerateStereoisomers(mol, options=opts))

    if compound_name in MANUAL_STEREO_OVERRIDES:
        valid_set = set(MANUAL_STEREO_OVERRIDES[compound_name])
        return [c for c in candidates if Chem.MolToSmiles(c) in valid_set]

    valid = []
    for cand in candidates:
        n_success = 0
        for seed in range(EMBED_N_TRIALS):
            test_mol = Chem.AddHs(Chem.Mol(cand))
            cid = AllChem.EmbedMolecule(
                test_mol, randomSeed=seed, useRandomCoords=True,
                maxAttempts=EMBED_MAX_ATTEMPTS_PER_TRIAL,
            )
            if cid != -1:
                n_success += 1
        if (n_success / EMBED_N_TRIALS) >= EMBED_SUCCESS_THRESHOLD:
            valid.append(cand)
    return valid


def load_parent_smiles(path, names):
    wb = openpyxl.load_workbook(path, data_only=False)
    ws = wb["Master_Library"]
    headers = [c.value for c in ws[1]]
    idx = {h: i for i, h in enumerate(headers)}
    rows = list(ws.iter_rows(min_row=2, values_only=True))

    def norm(s):
        return s.strip().lower() if s else ""

    wanted = {norm(n): n for n in names}
    found = {}
    for r in rows:
        cname = norm(r[idx["Compound_Name"]])
        if cname in wanted:
            found[wanted[cname]] = {
                "Source_IMPHY_IDs": r[idx["Source_IMPHY_IDs"]],
                "Compound_Name": r[idx["Compound_Name"]],
                "SMILES": r[idx["SMILES"]],
            }
    missing = [n for n in names if n not in found]
    if missing:
        print("!!! WARNING -- missing compounds:", missing)
        raise SystemExit(1)
    return [found[n] for n in names]


def load_stage3_protonation_states(path):
    wb = openpyxl.load_workbook(path, data_only=False)
    ws = wb.active
    headers = [c.value for c in ws[1]]
    idx = {h: i for i, h in enumerate(headers)}
    rows = list(ws.iter_rows(min_row=2, values_only=True))

    out = {}
    for r in rows:
        name = r[idx["Compound_Name"]]
        tag = r[idx["Protonation_Variant_Tag"]]
        smi = r[idx["Protonated_SMILES"]]
        rollup = r[idx["Rollup_Status"]]
        if tag is None or smi is None:
            continue
        out.setdefault(name, []).append((tag, smi, rollup))
    return out


def main():
    print("=" * 70)
    print("STAGE 4 -- Ligand Variant Assembly (extended pattern library)")
    print("=" * 70)

    parent_rows = load_parent_smiles(MASTER_LIBRARY_PATH, PILOT_COMPOUNDS)
    stage3_states = load_stage3_protonation_states(STAGE3_PATH)

    output_rows = []
    mismatch_flags = []

    for row in parent_rows:
        imphy_id = row["Source_IMPHY_IDs"]
        name = row["Compound_Name"]
        parent_smiles = row["SMILES"]

        print(f"\nProcessing: {name}  ({imphy_id})")

        parent_mol = Chem.MolFromSmiles(parent_smiles)
        stereo_mols = generate_stereoisomer_mols(parent_smiles, compound_name=name)
        n_stereo = len(stereo_mols)

        proto_states = stage3_states.get(name, [])
        n_proto = len(proto_states)

        print(f"   n_stereo={n_stereo}, n_protonation={n_proto}, expected variants={n_stereo * n_proto}")

        transform_chains = {}
        for p_tag, p_smiles, p_rollup in proto_states:
            try:
                chain = detect_transform_chain(parent_mol, p_smiles)
            except ValueError as e:
                print(f"   !!! Could not determine transform for {p_tag}: {e}")
                mismatch_flags.append((imphy_id, name, p_tag, str(e)))
                continue
            transform_chains[p_tag] = (chain, p_rollup)
            print(f"   {p_tag}: transform = {chain_label(chain)}")

        variant_count = 0
        for s_num, s_mol in enumerate(stereo_mols, start=1):
            s_tag = f"S{s_num}"
            for p_tag, (chain, p_rollup) in transform_chains.items():
                try:
                    variant_mol = apply_transform_chain(s_mol, chain)
                except Exception as e:
                    print(f"   !!! Failed applying {chain_label(chain)} to {s_tag}: {e}")
                    mismatch_flags.append((imphy_id, name, f"{s_tag}_{p_tag}", str(e)))
                    continue

                variant_smiles = Chem.MolToSmiles(variant_mol)
                variant_id = f"{imphy_id}_{s_tag}_{p_tag}"

                output_rows.append({
                    "Ligand_Variant_ID": variant_id,
                    "Ligand_Variant_ID_filesafe": sanitize_for_filename(variant_id),
                    "Source_IMPHY_IDs": imphy_id,
                    "Compound_Name": name,
                    "Stereo_Variant_Tag": s_tag,
                    "Protonation_Variant_Tag": p_tag,
                    "Final_SMILES": variant_smiles,
                    "Parent_SMILES": parent_smiles,
                    "Protonation_Rollup_Status": p_rollup,
                    "Transform_Chain": chain_label(chain),
                })
                variant_count += 1

        expected = n_stereo * n_proto
        if variant_count != expected:
            print(f"   !!! VARIANT_COUNT_MISMATCH: expected {expected}, got {variant_count}")
            mismatch_flags.append((imphy_id, name, "COUNT", f"expected {expected}, got {variant_count}"))
        else:
            print(f"   OK: {variant_count} variants generated, matches expected count.")

    out_wb = openpyxl.Workbook()
    ws = out_wb.active
    ws.title = "Stage4_Ligand_Variants"
    headers = [
        "Ligand_Variant_ID", "Ligand_Variant_ID_filesafe", "Source_IMPHY_IDs",
        "Compound_Name", "Stereo_Variant_Tag", "Protonation_Variant_Tag",
        "Final_SMILES", "Parent_SMILES", "Protonation_Rollup_Status",
        "Transform_Chain",
    ]
    ws.append(headers)
    for row in output_rows:
        ws.append([row[h] for h in headers])

    if mismatch_flags:
        ws2 = out_wb.create_sheet("MANUAL_REVIEW_flags")
        ws2.append(["Source_IMPHY_IDs", "Compound_Name", "Tag", "Issue"])
        for f in mismatch_flags:
            ws2.append(list(f))

    out_wb.save(OUTPUT_PATH)

    print("\n" + "=" * 70)
    print(f"DONE. Wrote {OUTPUT_PATH}")
    print(f"  Total ligand variants generated: {len(output_rows)}")
    print(f"  Flags requiring manual review: {len(mismatch_flags)}")
    print("=" * 70)


if __name__ == "__main__":
    main()

# ---------------------------------------------------------------------
# TO SWITCH TO THE FULL 456-COMPOUND RUN (do this only after the pilot
# regression check below passes):
#   1. Change PILOT_COMPOUNDS above to load every Compound_Name from
#      Master_Library_Compiled.xlsx instead of the fixed pilot list.
#   2. Rename OUTPUT_PATH to something like "Stage4_Full456_Ligand_Variants.xlsx".
#   3. Nothing else in this script needs to change -- the site-based
#      transform logic already works on any molecule, pilot or full.
# We'll do this as its own explicit step once the regression check
# confirms nothing broke.
# ---------------------------------------------------------------------
