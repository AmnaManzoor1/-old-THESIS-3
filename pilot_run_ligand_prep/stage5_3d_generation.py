"""
Stage 5 -- 3D Structure Generation
Ligand Preparation Pipeline | 13-compound pilot batch (27 ligand variants)
RUN THIS SCRIPT IN: pymol-env

WHAT THIS SCRIPT DOES (plain language):

Every ligand variant from Stage 4 is still, fundamentally, a 2D
description -- correct stereochemistry, correct charge, but no actual 3D
shape yet. This stage is where that changes: each variant gets embedded
into real 3D space, then energy-minimized to find its most physically
realistic conformation -- the shape it would actually tend to adopt.

HOW THIS WORKS, STEP BY STEP:

  1. EMBEDDING (generating candidate 3D shapes): for each ligand variant,
     we add explicit hydrogens (needed for a realistic 3D structure) and
     ask RDKit's ETKDGv3 algorithm to generate 20 different candidate 3D
     conformations (numConfs=20). Why 20 and not just 1? Because a
     molecule can fold into many different shapes, and picking the first
     one RDKit finds is not the same as finding the best one. We also
     prune near-duplicate conformers (pruneRmsThresh=0.5) so we don't
     waste effort separately optimizing two conformers that are basically
     the same shape.

  2. OPTIMIZATION (energy-minimizing each candidate): each of the 20
     candidate conformers gets refined with the MMFF94 force field
     (maxIters=2000) -- this is what actually finds each conformer's
     nearby energy minimum, correcting unrealistic bond lengths/angles
     from the initial embedding. If MMFF can't handle a particular
     molecule (its parameters don't cover every possible atom
     environment), we fall back to the older, more general UFF force
     field instead -- flagged when this happens, not silent.

  3. SELECTION (picking the one true structure): among all the conformers
     that successfully CONVERGED during optimization, we pick the one
     with the lowest final energy -- this is our best estimate of the
     molecule's real, stable 3D shape. If NONE converged (rare), we still
     pick the lowest-energy one available, but flag it explicitly as
     unconverged rather than quietly treating it as equivalent to a
     normal result.

  4. VERIFICATION: after all this 3D manipulation, we double back and
     check that nothing got silently corrupted -- the molecular formula
     and ring count should be unchanged from before optimization, and
     critically, we re-derive the stereochemistry directly from the final
     3D coordinates (AssignStereochemistryFrom3D) and confirm it still
     matches what Stages 1-4 intended. This catches a real failure mode:
     force-field optimization can, in rare cases, invert a stereocenter
     during aggressive geometry changes -- if that happened here, we need
     to know, not silently dock the wrong molecule.

A NOTE ON REPRODUCIBILITY (given what Stage 2 taught us): unlike Stage 2,
where we had to make a binary accept/reject call about specific candidate
stereoisomers (a decision that turned out to be sensitive to
platform-dependent embedding behavior), this stage only needs us to
select the best of a pool of 20 attempts. Minor platform differences in
exactly how many of the 20 embeddings succeed shouldn't change which
single lowest-energy structure ends up selected -- but we log the full
attempt/success/convergence counts per variant regardless, so if this
assumption turns out to be wrong for some particular compound, we'll see
it immediately rather than after the fact.

OUTPUT: Stage5_Pilot_3D_Structures.xlsx
One row per ligand variant, with: number of conformers attempted/embedded/
converged, the selected conformer's energy, optimization method used
(MMFF or UFF), convergence status, and QC flags. The actual 3D structures
(as SDF blocks) are saved to a separate folder for Stage 6 to consume.
"""

import os
import openpyxl
from rdkit import Chem
from rdkit.Chem import AllChem

STAGE4_PATH = "Stage4_Pilot_Ligand_Variants.xlsx"
OUTPUT_XLSX = "Stage5_Pilot_3D_Structures.xlsx"
SDF_OUTPUT_DIR = "stage5_3d_structures"

NUM_CONFS = 20
RANDOM_SEED = 42
PRUNE_RMS_THRESH = 0.5
MMFF_MAX_ITERS = 2000


def safe_filename(name):
    """
    Ligand_Variant_ID can contain characters that are illegal in Windows
    filenames (e.g. ':' and ';' from multi-plant Source_IMPHY_IDs values
    like "Nigella sativa:IMPHY003567; Curcuma longa:IMPHY003567_S1_P1").
    This replaces any such character with an underscore for the FILENAME
    only -- the original, untouched Ligand_Variant_ID is still what gets
    written into the spreadsheet, so no traceability is lost.
    """
    invalid = '<>:"/\\|?*;'
    out = name
    for ch in invalid:
        out = out.replace(ch, "_")
    while "__" in out:
        out = out.replace("__", "_")
    return out.strip("_ ")


def load_stage4_variants(path):
    wb = openpyxl.load_workbook(path, data_only=False)
    ws = wb.active
    headers = [c.value for c in ws[1]]
    idx = {h: i for i, h in enumerate(headers)}
    rows = list(ws.iter_rows(min_row=2, values_only=True))
    out = []
    for r in rows:
        out.append({
            "Ligand_Variant_ID": r[idx["Ligand_Variant_ID"]],
            "Source_IMPHY_IDs": r[idx["Source_IMPHY_IDs"]],
            "Compound_Name": r[idx["Compound_Name"]],
            "Final_SMILES": r[idx["Final_SMILES"]],
        })
    return out


def generate_and_select_conformer(smiles, variant_id):
    """
    Runs the full embed -> optimize -> select -> verify pipeline for one
    ligand variant. Returns a dict with all the QC information and the
    final selected molecule (with its one chosen conformer), or None for
    the molecule if embedding failed completely.
    """
    result = {
        "Ligand_Variant_ID": variant_id,
        "n_conformers_attempted": NUM_CONFS,
        "n_conformers_embedded": 0,
        "n_conformers_converged": 0,
        "optimization_method": None,
        "selected_energy_kcal_mol": None,
        "converged": None,
        "formula_match": None,
        "ring_count_match": None,
        "stereo_match_post_3d": None,
        "qc_flags": [],
        "final_mol": None,
    }

    mol_2d = Chem.MolFromSmiles(smiles)
    if mol_2d is None:
        result["qc_flags"].append("SMILES_PARSE_FAILED")
        return result

    pre_formula = Chem.rdMolDescriptors.CalcMolFormula(mol_2d)
    pre_ring_count = Chem.rdMolDescriptors.CalcNumRings(mol_2d)

    mol = Chem.AddHs(mol_2d)

    # --- Step 1: Embedding ---
    params = AllChem.ETKDGv3()
    params.randomSeed = RANDOM_SEED
    params.pruneRmsThresh = PRUNE_RMS_THRESH
    params.useRandomCoords = True  # fallback per spec if standard embed struggles
    conf_ids = list(AllChem.EmbedMultipleConfs(mol, numConfs=NUM_CONFS, params=params))
    result["n_conformers_embedded"] = len(conf_ids)

    if len(conf_ids) == 0:
        result["qc_flags"].append("EMBEDDING_FAILED")
        return result

    # --- Step 2: Optimization (MMFF primary, UFF fallback) ---
    mmff_props_ok = AllChem.MMFFGetMoleculeProperties(mol) is not None
    method = "MMFF"
    if mmff_props_ok:
        opt_results = AllChem.MMFFOptimizeMoleculeConfs(mol, maxIters=MMFF_MAX_ITERS)
        # opt_results is a list of (converged_flag, energy) per conformer;
        # converged_flag == 0 means converged
    else:
        method = "UFF"
        result["qc_flags"].append("MMFF_FAILED_UFF_USED")
        opt_results = AllChem.UFFOptimizeMoleculeConfs(mol, maxIters=MMFF_MAX_ITERS)

    if opt_results is None:
        result["qc_flags"].append("OPTIMIZATION_FAILED")
        return result

    result["optimization_method"] = method

    # --- Step 3: Selection ---
    converged_energies = [(cid, e) for cid, (conv, e) in zip(conf_ids, opt_results) if conv == 0]
    result["n_conformers_converged"] = len(converged_energies)

    if converged_energies:
        best_cid, best_energy = min(converged_energies, key=lambda x: x[1])
        result["converged"] = True
    else:
        # None converged -- fall back to lowest-energy unconverged conformer,
        # but flag it explicitly (per spec: never treat this as equivalent
        # to a normal converged result)
        all_energies = [(cid, e) for cid, (conv, e) in zip(conf_ids, opt_results)]
        best_cid, best_energy = min(all_energies, key=lambda x: x[1])
        result["converged"] = False
        result["qc_flags"].append("OPTIMIZATION_FAILED")  # per spec's failure condition wording

    result["selected_energy_kcal_mol"] = best_energy

    # Build final single-conformer molecule
    final_mol = Chem.Mol(mol)
    final_mol.RemoveAllConformers()
    final_mol.AddConformer(mol.GetConformer(best_cid), assignId=True)

    # --- Step 4: Verification ---
    post_formula = Chem.rdMolDescriptors.CalcMolFormula(final_mol)
    post_ring_count = Chem.rdMolDescriptors.CalcNumRings(final_mol)
    result["formula_match"] = (pre_formula == post_formula)
    result["ring_count_match"] = (pre_ring_count == post_ring_count)
    if not result["formula_match"] or not result["ring_count_match"]:
        result["qc_flags"].append("POST_OPTIMIZATION_STRUCTURE_MISMATCH")

    # Re-derive stereochemistry from the actual 3D coordinates and compare
    # to what we intended (the 2D mol's stereo assignment) -- catches the
    # rare case where force-field optimization inverted a stereocenter.
    check_mol = Chem.Mol(final_mol)
    Chem.AssignStereochemistryFrom3D(check_mol)
    check_mol_noH = Chem.RemoveHs(check_mol)
    intended_smiles = Chem.MolToSmiles(mol_2d)
    derived_smiles = Chem.MolToSmiles(check_mol_noH)
    result["stereo_match_post_3d"] = (intended_smiles == derived_smiles)
    if not result["stereo_match_post_3d"]:
        result["qc_flags"].append("STEREO_MISMATCH_POST_3D")

    result["final_mol"] = final_mol
    return result


def main():
    print("=" * 70)
    print("STAGE 5 -- 3D Structure Generation (13-compound pilot, 27 variants)")
    print("=" * 70)

    variants = load_stage4_variants(STAGE4_PATH)
    os.makedirs(SDF_OUTPUT_DIR, exist_ok=True)

    output_rows = []

    for v in variants:
        vid = v["Ligand_Variant_ID"]
        print(f"\nProcessing: {vid}  ({v['Compound_Name']})")
        print(f"   SMILES: {v['Final_SMILES']}")

        r = generate_and_select_conformer(v["Final_SMILES"], vid)

        print(f"   Conformers: {r['n_conformers_embedded']}/{r['n_conformers_attempted']} embedded, "
              f"{r['n_conformers_converged']} converged")
        print(f"   Optimization method: {r['optimization_method']}")
        print(f"   Selected energy: {r['selected_energy_kcal_mol']}, converged: {r['converged']}")
        print(f"   Formula match: {r['formula_match']}, ring count match: {r['ring_count_match']}")
        print(f"   Stereo match post-3D: {r['stereo_match_post_3d']}")
        if r["qc_flags"]:
            print(f"   !!! QC FLAGS: {r['qc_flags']}")

        rollup = "PASS_CLEAN"
        if "EMBEDDING_FAILED" in r["qc_flags"] or "OPTIMIZATION_FAILED" in r["qc_flags"] \
                or "STEREO_MISMATCH_POST_3D" in r["qc_flags"] \
                or "POST_OPTIMIZATION_STRUCTURE_MISMATCH" in r["qc_flags"]:
            rollup = "MANUAL_REVIEW"
        elif r["qc_flags"]:
            rollup = "PASS_WITH_FLAGS"

        output_rows.append({
            "Ligand_Variant_ID": vid,
            "Compound_Name": v["Compound_Name"],
            "n_conformers_embedded": r["n_conformers_embedded"],
            "n_conformers_converged": r["n_conformers_converged"],
            "Optimization_Method": r["optimization_method"],
            "Selected_Energy_kcal_mol": r["selected_energy_kcal_mol"],
            "Converged": r["converged"],
            "Formula_Match": r["formula_match"],
            "Ring_Count_Match": r["ring_count_match"],
            "Stereo_Match_Post_3D": r["stereo_match_post_3d"],
            "QC_Flags": ", ".join(r["qc_flags"]) if r["qc_flags"] else "none",
            "Rollup_Status": rollup,
        })

        if r["final_mol"] is not None:
            sdf_path = os.path.join(SDF_OUTPUT_DIR, f"{safe_filename(vid)}.sdf")
            writer = Chem.SDWriter(sdf_path)
            writer.write(r["final_mol"])
            writer.close()

    # -----------------------------------------------------------------
    out_wb = openpyxl.Workbook()
    ws = out_wb.active
    ws.title = "Stage5_3D_Structures"
    headers = [
        "Ligand_Variant_ID", "Compound_Name", "n_conformers_embedded",
        "n_conformers_converged", "Optimization_Method",
        "Selected_Energy_kcal_mol", "Converged", "Formula_Match",
        "Ring_Count_Match", "Stereo_Match_Post_3D", "QC_Flags", "Rollup_Status",
    ]
    ws.append(headers)
    for row in output_rows:
        ws.append([row[h] for h in headers])
    out_wb.save(OUTPUT_XLSX)

    n_pass = sum(1 for r in output_rows if r["Rollup_Status"] == "PASS_CLEAN")
    n_flags = sum(1 for r in output_rows if r["Rollup_Status"] == "PASS_WITH_FLAGS")
    n_manual = sum(1 for r in output_rows if r["Rollup_Status"] == "MANUAL_REVIEW")

    print("\n" + "=" * 70)
    print(f"DONE. Wrote {OUTPUT_XLSX}")
    print(f"  3D structures saved to: {SDF_OUTPUT_DIR}/")
    print(f"  PASS_CLEAN: {n_pass}   PASS_WITH_FLAGS: {n_flags}   MANUAL_REVIEW: {n_manual}")
    print("=" * 70)


if __name__ == "__main__":
    main()
