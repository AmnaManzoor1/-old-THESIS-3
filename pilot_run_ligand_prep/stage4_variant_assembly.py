"""
Stage 4 -- Ligand Variant Assembly & ID Assignment
Ligand Preparation Pipeline | 13-compound pilot batch
RUN THIS SCRIPT IN: pymol-env

WHAT THIS SCRIPT DOES (plain language):

This is where Stage 2's stereoisomers and Stage 3's protonation states
actually get combined into final "ligand variants" -- the molecules that
will go on to 3D generation (Stage 5) and docking.

THE CORE PROBLEM: Stage 2 and Stage 3 each started independently from the
same parent 2D structure and answered a different question (Stage 2: what
are the possible 3D shapes? Stage 3: what's the possible net charge?). To
combine them, we can't just paste two SMILES strings together -- we need
to apply the SAME protonation change to EACH stereoisomer, correctly,
every time.

HOW THIS SCRIPT SOLVES IT:
For each compound, we compare the parent SMILES to each Dimorphite-DL
protonation output and work out what actually changed chemically -- e.g.
"a carboxylic acid -OH lost its proton and became -O-", or "an amine
-NH2 gained a proton and became -NH3+". We recognize these changes using
SMARTS patterns (a way of describing a functional group's structure that
RDKit can search for), which lets us apply that exact same transformation
directly onto each Stage 2 stereoisomer -- since protonation happens at a
specific functional group elsewhere in the molecule, this works correctly
regardless of which stereoisomer we're touching; it doesn't interfere
with the stereocenters at all.

SELF-CHECK BUILT IN: for every protonation transform we apply, we also
apply it to the plain, unmodified parent structure and confirm the result
exactly matches Dimorphite-DL's original output (after canonicalization).
If it doesn't match, we stop and flag it rather than silently proceeding
with a transform that might be wrong.

HONEST LIMITATION (documented, not hidden): the transform-detection logic
here recognizes the THREE functional-group patterns actually present in
this 13-compound pilot: carboxylic acid deprotonation, primary amine
protonation, and pyridine-type aromatic nitrogen protonation. Scaling to
all 456 compounds will surface other functional groups (e.g. phenols,
secondary/tertiary amines, phosphates) that this pattern library doesn't
yet cover -- that's a TODO for the full run, not something silently
assumed to be handled.

OUTPUT: Stage4_Pilot_Ligand_Variants.xlsx
One row per final ligand variant, with Ligand_Variant_ID
(IMPHY_ID_S{n}_P{n}), full traceability back to parent/stereo/protonation
source, and a VARIANT_COUNT_MISMATCH check per compound.
"""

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

PILOT_COMPOUNDS = [
    "3-Carene", "alpha-Fenchene", "6-Hydroxycyclohexa-2,4-dien-1-one",
    "p-Mentha-1,5,8-triene", "Allo-Aromadendrene", "alpha-Fenchyl alcohol",
    "D-Glucosamine", "D-Glucuronic Acid", "Tiglic acid", "Nicotinic acid",
    "Norvaline", "D-arabinonic acid", "Salannin",
]

# --- SMARTS patterns for the protonation transforms present in THIS pilot ---
# (documented limitation: extend this library before the full 456-run)
CARBOXYLIC_ACID_OH = Chem.MolFromSmarts("[CX3](=O)[OX2H1]")
PRIMARY_AMINE_NH2 = Chem.MolFromSmarts("[NX3;H2;!$(NC=O)]")
PYRIDINE_N_H0 = Chem.MolFromSmarts("[n;H0]")


def net_formal_charge(mol):
    return sum(a.GetFormalCharge() for a in mol.GetAtoms())


def deprotonate_carboxylic_acid(mol):
    matches = mol.GetSubstructMatches(CARBOXYLIC_ACID_OH)
    if len(matches) != 1:
        raise ValueError(f"expected exactly 1 carboxylic acid match, got {len(matches)}")
    o_idx = matches[0][2]  # pattern order: [C](=O)[OH] -> idx 0=C,1=O(=O),2=O(H)
    rw = Chem.RWMol(mol)
    atom = rw.GetAtomWithIdx(o_idx)
    atom.SetFormalCharge(-1)
    atom.SetNoImplicit(True)
    atom.SetNumExplicitHs(0)
    out = rw.GetMol()
    Chem.SanitizeMol(out)
    return out


def protonate_primary_amine(mol):
    matches = mol.GetSubstructMatches(PRIMARY_AMINE_NH2)
    if len(matches) != 1:
        raise ValueError(f"expected exactly 1 primary amine match, got {len(matches)}")
    n_idx = matches[0][0]
    rw = Chem.RWMol(mol)
    atom = rw.GetAtomWithIdx(n_idx)
    atom.SetFormalCharge(1)
    atom.SetNoImplicit(True)
    atom.SetNumExplicitHs(3)
    out = rw.GetMol()
    Chem.SanitizeMol(out)
    return out


def protonate_pyridine_n(mol):
    matches = mol.GetSubstructMatches(PYRIDINE_N_H0)
    if len(matches) != 1:
        raise ValueError(f"expected exactly 1 pyridine-type N match, got {len(matches)}")
    n_idx = matches[0][0]
    rw = Chem.RWMol(mol)
    atom = rw.GetAtomWithIdx(n_idx)
    atom.SetFormalCharge(1)
    atom.SetNoImplicit(True)
    atom.SetNumExplicitHs(1)
    out = rw.GetMol()
    Chem.SanitizeMol(out)
    return out


# Registry of known transforms, tried in this order when auto-detecting
# what changed between a parent structure and a Dimorphite-DL output.
KNOWN_TRANSFORMS = [
    ("DEPROTONATE_CARBOXYLIC_ACID", deprotonate_carboxylic_acid),
    ("PROTONATE_PRIMARY_AMINE", protonate_primary_amine),
    ("PROTONATE_PYRIDINE_N", protonate_pyridine_n),
]


def detect_transform_chain(parent_mol, target_smiles):
    """
    Figures out which sequence of known transforms, applied to parent_mol,
    reproduces target_smiles exactly (by canonical SMILES comparison).
    Returns a list of transform names (possibly empty, if no change / same
    net charge and structure), or raises if nothing in our known-transform
    library reproduces the target -- this is the safety net that stops us
    from silently mis-assigning charges we don't actually understand.
    """
    target_canon = Chem.MolToSmiles(Chem.MolFromSmiles(target_smiles))
    parent_canon = Chem.MolToSmiles(parent_mol)

    if target_canon == parent_canon:
        return []  # no change needed

    # Try each single known transform
    for name, func in KNOWN_TRANSFORMS:
        try:
            candidate = func(Chem.Mol(parent_mol))
        except ValueError:
            continue  # pattern doesn't even appear in this molecule
        if Chem.MolToSmiles(candidate) == target_canon:
            return [name]

    # Try combinations of two transforms (covers zwitterions, e.g. Norvaline)
    for name1, func1 in KNOWN_TRANSFORMS:
        try:
            step1 = func1(Chem.Mol(parent_mol))
        except ValueError:
            continue
        for name2, func2 in KNOWN_TRANSFORMS:
            if name1 == name2:
                continue
            try:
                step2 = func2(Chem.Mol(step1))
            except ValueError:
                continue
            if Chem.MolToSmiles(step2) == target_canon:
                return [name1, name2]

    raise ValueError(
        f"Could not reproduce target protonation state {target_canon!r} from parent "
        f"{parent_canon!r} using any known transform (or pair of transforms). "
        f"This compound needs a new pattern added to KNOWN_TRANSFORMS -- flagging "
        f"rather than silently guessing."
    )


def apply_transform_chain(mol, chain):
    transform_funcs = dict(KNOWN_TRANSFORMS)
    out = Chem.Mol(mol)
    for name in chain:
        out = transform_funcs[name](out)
    return out


def load_pilot_parent_smiles(path, names):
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
    """Returns dict: Compound_Name -> list of (Protonation_Variant_Tag, Protonated_SMILES, Rollup_Status)"""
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
            continue  # e.g. a MANUAL_REVIEW row with no usable structure
        out.setdefault(name, []).append((tag, smi, rollup))
    return out


EMBED_N_TRIALS = 20
EMBED_MAX_ATTEMPTS_PER_TRIAL = 20
EMBED_SUCCESS_THRESHOLD = 0.5

# MANUAL CHEMISTRY-LITERATURE OVERRIDE for 3-Carene -- must match
# stage2_stereo_enumeration.py's MANUAL_STEREO_OVERRIDES exactly. See that
# script for the full documented reasoning and citation.
MANUAL_STEREO_OVERRIDES = {
    "3-Carene": [
        "CC1=CC[C@@H]2[C@H](C1)C2(C)C",
        "CC1=CC[C@H]2[C@@H](C1)C2(C)C",
    ],
}


def generate_stereoisomer_mols(parent_smiles, compound_name=None, max_isomers=16):
    """Must match stage2_stereo_enumeration.py's logic EXACTLY: check for a
    documented manual chemistry override first (currently: 3-Carene, see
    MANUAL_STEREO_OVERRIDES above); otherwise generate the full
    combinatorial set (tryEmbedding=False) and validate each candidate's
    geometric feasibility with a majority-vote test across 20
    independently-seeded embedding attempts (>=50% must succeed)."""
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




def main():
    print("=" * 70)
    print("STAGE 4 -- Ligand Variant Assembly & ID Assignment (13-compound pilot)")
    print("=" * 70)

    parent_rows = load_pilot_parent_smiles(MASTER_LIBRARY_PATH, PILOT_COMPOUNDS)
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

        # Work out the transform chain needed for each protonation state,
        # validating against the parent structure first (self-check).
        transform_chains = {}
        for p_tag, p_smiles, p_rollup in proto_states:
            try:
                chain = detect_transform_chain(parent_mol, p_smiles)
            except ValueError as e:
                print(f"   !!! Could not determine transform for {p_tag}: {e}")
                mismatch_flags.append((imphy_id, name, p_tag, str(e)))
                continue
            transform_chains[p_tag] = (chain, p_rollup)
            print(f"   {p_tag}: transform chain = {chain or '(no change)'}")

        variant_count = 0
        for s_num, s_mol in enumerate(stereo_mols, start=1):
            s_tag = f"S{s_num}"
            for p_tag, (chain, p_rollup) in transform_chains.items():
                try:
                    variant_mol = apply_transform_chain(s_mol, chain)
                except Exception as e:
                    print(f"   !!! Failed applying {chain} to {s_tag}: {e}")
                    mismatch_flags.append((imphy_id, name, f"{s_tag}_{p_tag}", str(e)))
                    continue

                variant_smiles = Chem.MolToSmiles(variant_mol)
                variant_id = f"{imphy_id}_{s_tag}_{p_tag}"

                output_rows.append({
                    "Ligand_Variant_ID": variant_id,
                    "Source_IMPHY_IDs": imphy_id,
                    "Compound_Name": name,
                    "Stereo_Variant_Tag": s_tag,
                    "Protonation_Variant_Tag": p_tag,
                    "Final_SMILES": variant_smiles,
                    "Parent_SMILES": parent_smiles,
                    "Protonation_Rollup_Status": p_rollup,
                    "Transform_Chain": " -> ".join(chain) if chain else "none",
                })
                variant_count += 1

        expected = n_stereo * n_proto
        if variant_count != expected:
            print(f"   !!! VARIANT_COUNT_MISMATCH: expected {expected}, got {variant_count}")
            mismatch_flags.append((imphy_id, name, "COUNT", f"expected {expected}, got {variant_count}"))
        else:
            print(f"   OK: {variant_count} variants generated, matches expected count.")

    # -----------------------------------------------------------------
    out_wb = openpyxl.Workbook()
    ws = out_wb.active
    ws.title = "Stage4_Ligand_Variants"
    headers = [
        "Ligand_Variant_ID", "Source_IMPHY_IDs", "Compound_Name",
        "Stereo_Variant_Tag", "Protonation_Variant_Tag", "Final_SMILES",
        "Parent_SMILES", "Protonation_Rollup_Status", "Transform_Chain",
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
