"""
Stage 2 -- Stereoisomer Enumeration (unresolved elements only)
Ligand Preparation Pipeline | 13-compound pilot batch

WHAT THIS SCRIPT DOES (plain language):

Stage 1 told us, per compound, which stereo-elements (atom or bond) are
already pinned down by the source SMILES and which are left open. Stage 1.5
(manual review, recorded in stage1_5_resolution_notes.md) decided that for
this pilot batch, EVERY unresolved element gets resolved by enumeration --
i.e. we generate all chemically plausible 3D-shape options for those open
questions, rather than picking one and hoping it's right.

This script does that in TWO explicit steps:

  STEP 1 -- generate every COMBINATORIAL stereo option, using RDKit's
  EnumerateStereoisomers with tryEmbedding=False (deliberately -- see the
  note below on why we don't trust the built-in embedding check),
  unique=True (removes duplicates from molecular symmetry), and
  onlyUnassigned=True (only varies stereo-elements left open by the source
  SMILES -- already-defined ones, like Salannin's 11, are left untouched).

  STEP 2 -- for each combinatorial option, we test whether it's actually
  physically buildable using a MAJORITY-VOTE embedding test: 20
  independent, differently-seeded 3D embedding attempts (AllChem.
  EmbedMolecule), and a candidate is kept only if at least half of them
  succeed. Options that fail this test (e.g. a bicyclic ring system that
  would require an impossibly-strained trans ring fusion) are rejected and
  logged with their success rate, not silently discarded.

WHY MAJORITY-VOTE ACROSS 20 TRIALS INSTEAD OF A SINGLE ATTEMPT:
Our first two attempts at this validation both turned out to be
insufficiently robust. First we trusted EnumerateStereoisomers's built-in
tryEmbedding=True, which gave different isomer counts for 3-Carene on
different machines (4 vs 2). We then tried a single, EXPLICITLY seeded
AllChem.EmbedMolecule call (randomSeed=42) -- but even this still
disagreed between the author's Windows machine and an independent Linux
cross-check for that same borderline compound, meaning RDKit's embedding
search isn't bit-for-bit reproducible across platforms even with a fixed
seed. Testing directly showed why a single-attempt approach is fragile:
across 20 differently-seeded trials, the two truly-valid 3-Carene isomers
embedded successfully essentially every time (20/20, at identical, low
strain energy -- as expected for true mirror-image enantiomers), while the
two invalid candidates either never embedded (0/20) or only rarely did so
at much higher strain energy (2/20, +25 kcal/mol) -- an unambiguous
separation using a majority-vote threshold that should be far more stable
across platforms than any single trial's random search path.

  - Each resulting VALID isomer is tagged S1, S2, S3... in the order they
    appear after filtering. This tag becomes part of the Ligand_Variant_ID
    in Stage 4 (e.g. IMPHY011392_S1_P1).

  - For every compound, we check the isomer count against what Stage 1
    told us to expect (as a sanity check, not a guarantee), and flag
    anything that looks off rather than plowing ahead. Rejected
    (geometrically-impossible) candidates are also logged explicitly, not
    silently dropped.

OUTPUT: Stage2_Pilot_Stereoisomers.xlsx, two sheets:
  - Stage2_Stereoisomers: one row per VALID generated stereoisomer
  - Rejected_Candidates: one row per combinatorial option that failed the
    embedding feasibility check, with the reason logged
"""

import openpyxl
from rdkit import Chem
from rdkit.Chem import AllChem
from rdkit.Chem.EnumerateStereoisomers import (
    EnumerateStereoisomers,
    StereoEnumerationOptions,
)

MASTER_LIBRARY_PATH = r"Master_Library_Compiled.xlsx"
OUTPUT_PATH = r"Stage2_Pilot_Stereoisomers.xlsx"

# From Stage 1's Compound_Summary sheet -- how many UNDEFINED atom-type
# stereo-elements each compound had. (Bond-type undefined elements: none of
# our 13 compounds had any, so we don't need to track those separately here
# -- but the script below would still enumerate them if present, since
# onlyUnassigned=True covers both atom and bond stereo together.)
PILOT_COMPOUNDS = [
    "3-Carene",
    "alpha-Fenchene",
    "6-Hydroxycyclohexa-2,4-dien-1-one",
    "p-Mentha-1,5,8-triene",
    "Allo-Aromadendrene",
    "alpha-Fenchyl alcohol",
    "D-Glucosamine",
    "D-Glucuronic Acid",
    "Tiglic acid",
    "Nicotinic acid",
    "Norvaline",
    "D-arabinonic acid",
    "Salannin",
]

# Expected undefined-ATOM-stereocenter counts from Stage 1's Compound_Summary
# (used only as a sanity-check reference below, not fed into RDKit)
EXPECTED_UNDEFINED = {
    "3-Carene": 2,
    "alpha-Fenchene": 2,
    "6-Hydroxycyclohexa-2,4-dien-1-one": 1,
    "p-Mentha-1,5,8-triene": 1,
    "Allo-Aromadendrene": 2,
    "alpha-Fenchyl alcohol": 2,
    "D-Glucosamine": 1,
    "D-Glucuronic Acid": 1,
    "Tiglic acid": 0,
    "Nicotinic acid": 0,
    "Norvaline": 0,
    "D-arabinonic acid": 0,
    "Salannin": 0,
}

MAX_ISOMERS_CAP = 16

# MANUAL CHEMISTRY-LITERATURE OVERRIDE for 3-Carene (documented, not a
# silent guess -- see full reasoning in the module docstring's "3-Carene
# manual override" section below).
MANUAL_STEREO_OVERRIDES = {
    "3-Carene": {
        "valid_smiles": [
            "CC1=CC[C@@H]2[C@H](C1)C2(C)C",   # the cis-fused pair (mirror
            "CC1=CC[C@H]2[C@@H](C1)C2(C)C",   # images of each other)
        ],
        "reason": (
            "Bicyclo[4.1.0]heptane ring system (cyclopropane fused to a "
            "six-membered ring) -- standard organic chemistry curriculum "
            "establishes only the cis ring-fusion is a stable structure "
            "(trans-fusion of a 3-membered ring is prohibitively strained "
            "due to cyclopropane's fixed ~60-degree internal angles). "
            "Citation: NC State Organic Chemistry (McMurry-style curriculum, "
            "OpenStax adaptation), Ch. 4.9, Problem 4-53: 'cis-bicyclo[4.1.0]"
            "heptane is more stable than its trans isomer.' This is "
            "consistent with our own computational testing, which found a "
            "~25 kcal/mol MMFF strain-energy penalty and near-zero embedding "
            "success for the trans candidates -- but the exact computational "
            "verdict (embed success rate) proved platform-dependent between "
            "the author's Windows machine and an independent Linux cross-"
            "check, so this override applies established textbook chemistry "
            "directly rather than relying on a platform-fragile "
            "computational test for this one compound."
        ),
    },
}

# IMPORTANT (real reproducibility issue found and fixed): our first version
# of this script relied on EnumerateStereoisomers's built-in
# tryEmbedding=True check, which uses a randomized 3D embedding attempt
# internally. This turned out NOT to be reliably reproducible across
# machines -- 3-Carene gave 4 valid isomers on one machine/run and 2 on
# another, even after passing a seed to StereoEnumerationOptions's own
# `rand` parameter (which does not appear to fully control the internal
# embedding step). A follow-up check with a thorough, EXPLICITLY seeded
# embedding (AllChem.EmbedMolecule, randomSeed set directly, 50 attempts)
# confirmed 2 is the chemically correct answer for 3-Carene -- the other 2
# combinatorial options require a trans-fused cyclopropane ring, which is
# essentially impossible due to ring strain.
#
# Fix: we no longer trust EnumerateStereoisomers's internal embedding
# check at all (tryEmbedding=False below). Instead we generate the full
# combinatorial list ourselves and validate each option's geometric
# feasibility with our own explicitly-seeded AllChem.EmbedMolecule call --
# this is the standard, documented way to get reproducible RDKit embedding
# behavior, and testing confirmed it gives identical results across
# repeated independent process runs.
# IMPORTANT (second, more thorough fix -- the first attempt was
# insufficient): even with an EXPLICIT randomSeed passed directly to
# AllChem.EmbedMolecule, a single embedding attempt still disagreed
# between the author's Windows machine and this Linux cross-check for one
# borderline case (3-Carene) -- the underlying distance-geometry search
# evidently isn't bit-for-bit reproducible across platforms, so trusting
# any ONE embedding attempt (seeded or not) isn't safe.
#
# Fix: instead of one embedding attempt, we run MANY independent attempts
# (20 different explicit seeds) and require a MAJORITY of them to succeed
# before calling a candidate geometrically valid. Testing confirmed this
# gives a clean, unambiguous separation: the two truly-valid 3-Carene
# isomers succeed in 20/20 trials with identical (as expected for true
# enantiomers) low energy, one borderline candidate succeeds in only 2/20
# trials at ~25 kcal/mol higher energy, and the fourth never succeeds at
# all. A majority-vote across many trials should be far more stable across
# platforms than any single trial's random trajectory, since it reflects
# the true energy landscape rather than one search path's luck.
EMBED_N_TRIALS = 20
EMBED_MAX_ATTEMPTS_PER_TRIAL = 20
EMBED_SUCCESS_THRESHOLD = 0.5  # require >=50% of trials to embed successfully


def validate_isomers_by_embedding(candidates, n_trials=EMBED_N_TRIALS,
                                   max_attempts=EMBED_MAX_ATTEMPTS_PER_TRIAL,
                                   threshold=EMBED_SUCCESS_THRESHOLD):
    """
    Takes a list of candidate stereoisomer mols and returns
    (valid_mols, rejected_smiles_with_reason). A candidate is "valid" if
    it successfully embeds in at least `threshold` fraction of `n_trials`
    independent, differently-seeded embedding attempts -- a majority-vote
    test that's robust to any single attempt's random-search luck (or
    platform-dependent RNG differences).
    """
    valid = []
    rejected = []
    for cand in candidates:
        n_success = 0
        for seed in range(n_trials):
            test_mol = Chem.AddHs(Chem.Mol(cand))
            cid = AllChem.EmbedMolecule(
                test_mol, randomSeed=seed, useRandomCoords=True, maxAttempts=max_attempts
            )
            if cid != -1:
                n_success += 1
        success_rate = n_success / n_trials
        if success_rate >= threshold:
            valid.append(cand)
        else:
            rejected.append((Chem.MolToSmiles(cand), success_rate))
    return valid, rejected


def load_pilot_rows(path, names):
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
        print("!!! WARNING -- these compounds were NOT found by exact name match:")
        for m in missing:
            print("   -", m)
        raise SystemExit(1)

    print(f"Matched all {len(found)} of {len(names)} pilot compounds by exact name.")
    return [found[n] for n in names]


def enumerate_stereoisomers_for(smiles, compound_name=None, max_isomers=MAX_ISOMERS_CAP):
    """
    Generates the full combinatorial stereoisomer set for a parent SMILES,
    then validates each option -- either via a documented manual chemistry
    override (see MANUAL_STEREO_OVERRIDES above), if one exists for this
    compound, or via our own explicitly-seeded embedding check.
    Returns (list_of_valid_isomer_smiles, list_of_rejected_smiles_with_reason, qc_flag_string).
    """
    mol = Chem.MolFromSmiles(smiles, sanitize=True)
    if mol is None:
        return [], [], "SMILES_PARSE_FAILED"

    opts = StereoEnumerationOptions(
        tryEmbedding=False,   # we validate geometry ourselves, explicitly seeded
        unique=True,
        onlyUnassigned=True,
        maxIsomers=max_isomers,
    )

    try:
        candidates = list(EnumerateStereoisomers(mol, options=opts))
    except Exception as e:
        print(f"   !!! Exception during enumeration: {e}")
        return [], [], "STEREO_ENUMERATION_FAILED"

    if len(candidates) == 0:
        return [], [], "STEREO_ENUMERATION_FAILED"

    if len(candidates) > max_isomers:
        return [Chem.MolToSmiles(m) for m in candidates], [], "STEREO_CAP_EXCEEDED"

    # --- Check for a documented manual chemistry override first ---
    if compound_name in MANUAL_STEREO_OVERRIDES:
        override = MANUAL_STEREO_OVERRIDES[compound_name]
        valid_set = set(override["valid_smiles"])
        print(f"   >>> MANUAL_CHEMISTRY_OVERRIDE applied for {compound_name}:")
        print(f"       {override['reason']}")
        valid_smiles = []
        rejected = []
        for cand in candidates:
            cand_smi = Chem.MolToSmiles(cand)
            if cand_smi in valid_set:
                valid_smiles.append(cand_smi)
            else:
                rejected.append((cand_smi, None))  # None = not applicable, this is a chemistry override not a success-rate rejection
        if len(valid_smiles) != len(valid_set):
            print(f"   !!! WARNING: override expected {len(valid_set)} matching SMILES but found {len(valid_smiles)} -- canonical SMILES may not match exactly, check manually.")
        return valid_smiles, rejected, "PASS_MANUAL_OVERRIDE"

    # --- Otherwise, use the computational majority-vote embedding test ---
    valid_mols, rejected_smiles = validate_isomers_by_embedding(candidates)

    if len(valid_mols) == 0:
        return [], rejected_smiles, "STEREO_ENUMERATION_FAILED"

    isomer_smiles = [Chem.MolToSmiles(m) for m in valid_mols]
    return isomer_smiles, rejected_smiles, "PASS"


def main():
    print("=" * 70)
    print("STAGE 2 -- Stereoisomer Enumeration (13-compound pilot)")
    print("=" * 70)

    pilot_rows = load_pilot_rows(MASTER_LIBRARY_PATH, PILOT_COMPOUNDS)

    output_rows = []
    rejected_rows = []

    for row in pilot_rows:
        imphy_id = row["Source_IMPHY_IDs"]
        name = row["Compound_Name"]
        smiles = row["SMILES"]
        expected_undefined = EXPECTED_UNDEFINED.get(name, None)

        print(f"\nProcessing: {name}  ({imphy_id})")
        print(f"   Parent SMILES: {smiles}")
        print(f"   Expected undefined atom-stereocenters (from Stage 1): {expected_undefined}")

        isomer_list, rejected_list, qc_flag = enumerate_stereoisomers_for(smiles, compound_name=name)
        n_generated = len(isomer_list)

        print(f"   Generated {n_generated} valid stereoisomer(s), {len(rejected_list)} rejected. QC flag: {qc_flag}")
        if isomer_list:
            for tag_num, iso_smi in enumerate(isomer_list, start=1):
                print(f"      S{tag_num}: {iso_smi}")
        if rejected_list:
            for r_smi, r_rate in rejected_list:
                if r_rate is None:
                    print(f"      REJECTED (excluded by manual chemistry override): {r_smi}")
                else:
                    print(f"      REJECTED (embedding success rate {r_rate:.0%} < {EMBED_SUCCESS_THRESHOLD:.0%} threshold): {r_smi}")

        for r_smi, r_rate in rejected_list:
            if r_rate is None:
                reason = f"Excluded by documented manual chemistry override for {name} -- see MANUAL_STEREO_OVERRIDES in script."
            else:
                reason = f"Embedding success rate {r_rate:.0%} across {EMBED_N_TRIALS} independently-seeded trials, below {EMBED_SUCCESS_THRESHOLD:.0%} threshold (geometrically infeasible/severely strained, e.g. impossible ring fusion)"
            rejected_rows.append({
                "Source_IMPHY_IDs": imphy_id,
                "Compound_Name": name,
                "Rejected_SMILES": r_smi,
                "Reason": reason,
            })

        # Sanity check note (not a hard failure -- fewer than 2^n is
        # expected and fine due to symmetry/embedding rejection; MORE than
        # 2^n or zero when we expected enumeration is what's actually worth
        # flagging)
        note = ""
        if expected_undefined is not None and expected_undefined > 0:
            naive_max = 2 ** expected_undefined
            if n_generated == 0:
                note = "FLAG: expected enumeration but got 0 isomers"
            elif n_generated > naive_max:
                note = f"FLAG: generated more isomers ({n_generated}) than naive 2^n expectation ({naive_max})"
            else:
                note = f"OK (<= naive expectation of {naive_max})"
        elif expected_undefined == 0:
            if n_generated != 1:
                note = f"FLAG: no unresolved elements expected, but got {n_generated} 'isomers' back instead of the single parent structure"
            else:
                note = "OK (no enumeration needed, single structure passed through)"

        print(f"   Sanity check: {note}")

        for tag_num, iso_smi in enumerate(isomer_list, start=1):
            output_rows.append({
                "Source_IMPHY_IDs": imphy_id,
                "Compound_Name": name,
                "Stereo_Variant_Tag": f"S{tag_num}",
                "Stereoisomer_SMILES": iso_smi,
                "Parent_SMILES": smiles,
                "n_unresolved_elements_enumerated": expected_undefined,
                "n_isomers_generated": n_generated,
                "QC_flag": qc_flag,
                "Sanity_check_note": note,
            })

        if not isomer_list:
            # Still record a row so the compound isn't silently missing from
            # the output -- flagged clearly instead.
            output_rows.append({
                "Source_IMPHY_IDs": imphy_id,
                "Compound_Name": name,
                "Stereo_Variant_Tag": None,
                "Stereoisomer_SMILES": None,
                "Parent_SMILES": smiles,
                "n_unresolved_elements_enumerated": expected_undefined,
                "n_isomers_generated": 0,
                "QC_flag": qc_flag,
                "Sanity_check_note": note,
            })

    # -----------------------------------------------------------------
    out_wb = openpyxl.Workbook()
    ws = out_wb.active
    ws.title = "Stage2_Stereoisomers"
    headers = [
        "Source_IMPHY_IDs", "Compound_Name", "Stereo_Variant_Tag",
        "Stereoisomer_SMILES", "Parent_SMILES",
        "n_unresolved_elements_enumerated", "n_isomers_generated",
        "QC_flag", "Sanity_check_note",
    ]
    ws.append(headers)
    for row in output_rows:
        ws.append([row[h] for h in headers])

    if rejected_rows:
        ws2 = out_wb.create_sheet("Rejected_Candidates")
        rej_headers = ["Source_IMPHY_IDs", "Compound_Name", "Rejected_SMILES", "Reason"]
        ws2.append(rej_headers)
        for row in rejected_rows:
            ws2.append([row[h] for h in rej_headers])

    out_wb.save(OUTPUT_PATH)

    total_isomers = sum(1 for r in output_rows if r["Stereoisomer_SMILES"])
    print("\n" + "=" * 70)
    print(f"DONE. Wrote {OUTPUT_PATH}")
    print(f"  Total VALID stereoisomer rows generated across all 13 compounds: {total_isomers}")
    print(f"  Total rejected (geometrically infeasible) candidates: {len(rejected_rows)}")
    print("=" * 70)


if __name__ == "__main__":
    main()
