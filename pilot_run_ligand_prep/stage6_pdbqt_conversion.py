"""
Stage 6 -- PDBQT Conversion
Ligand Preparation Pipeline | 13-compound pilot batch (27 ligand variants)
RUN THIS SCRIPT IN: pymol-env

WHAT THIS SCRIPT DOES (plain language):

This is the last step before docking. AutoDock Vina doesn't read SMILES
or SDF files directly -- it needs a specific file format called PDBQT,
which is basically a 3D structure (like the SDF files from Stage 5) plus
two extra pieces of information Vina needs to actually do docking:

  1. PARTIAL ATOMIC CHARGES -- not just the overall molecule's formal
     charge (e.g. -1 for a carboxylate), but an estimated charge on EVERY
     individual atom, since electrostatics between the ligand and the
     protein's zinc/active site depend on where exactly charge sits within
     the molecule, not just the total. We use the Gasteiger charge model
     (same model, for consistency, as was used for the receptor's
     Zn2+/7xCa2+ charges during receptor prep).

  2. A "TORSION TREE" -- Vina needs to know which bonds in the molecule
     are allowed to rotate freely during docking (like most single bonds)
     versus which are rigid (like double bonds or ring bonds). This is
     represented as a ROOT (a rigid starting fragment) with BRANCHes
     coming off it at each rotatable bond, ending in ENDBRANCH markers --
     literally a tree structure describing the molecule's flexibility.

This script uses Meeko (the modern, actively-maintained tool for exactly
this conversion, replacing the older MGLTools/AutoDockTools -- per the
frozen spec, this project does NOT use MGLTools for ligand prep, only
Meeko) to do both steps: MoleculePreparation() calculates charges and
figures out the torsion tree, and PDBQTWriterLegacy actually writes the
final .pdbqt file.

PARAMETERS (from the frozen spec):
  charge_model='gasteiger'    -- matches receptor prep's charge model
  rigid_macrocycles=False     -- large rings (like Salannin's) are allowed
                                 to flex during docking rather than being
                                 treated as one rigid block; this is a
                                 deliberate choice for macrocycle-containing
                                 compounds like Salannin
  min_ring_size=7             -- these two together define what counts as
  max_ring_size=33               a "macrocycle" for the flexibility rule
                                 above (Meeko's defaults, kept as-is)

QC CHECKS PER VARIANT (per the frozen spec, all explicit, none skipped):
  - PDBQTWriterLegacy must report success (is_ok=True)
  - The PDBQT's REAL atom count must match the expected heavy-atom +
    polar-H count from the source structure (catches silent atom loss/
    duplication). NOTE: for any ligand with rings, Meeko must break at
    least one bond per ring to represent the molecule as an acyclic
    torsion tree, and inserts a pair of "G" (glue) pseudo-atoms at each
    break point to hold the ring geometry together -- these are expected,
    correct additions (not real atoms), so they're counted and reported
    separately rather than being mistaken for a structural error.
  - NO real atom may have an unexpected exactly-zero Gasteiger charge --
    this specific check exists because a real bug during receptor prep
    once silently zeroed out the Zn2+/Ca2+ charges, so we check for the
    ligand equivalent of that failure mode here too. (Glue pseudo-atoms
    are excluded from this check since they're expected to show 0.000 by
    design -- they carry no real electron density.)
  - The torsion tree must be properly balanced -- every BRANCH must have a
    matching ENDBRANCH

Only variants that passed Stage 5 with rollup status PASS_CLEAN or
PASS_WITH_FLAGS are processed here; anything Stage 5 sent to
MANUAL_REVIEW is skipped and flagged, not silently converted anyway.

OUTPUT: Stage6_Pilot_PDBQT_Conversion.xlsx (per-variant QC summary) plus
one .pdbqt file per successfully-converted variant, saved to
stage6_pdbqt_files/
"""

import os
import openpyxl
from rdkit import Chem
from meeko import MoleculePreparation, PDBQTWriterLegacy

STAGE5_XLSX = "Stage5_Pilot_3D_Structures.xlsx"
SDF_INPUT_DIR = "stage5_3d_structures"
OUTPUT_XLSX = "Stage6_Pilot_PDBQT_Conversion.xlsx"
PDBQT_OUTPUT_DIR = "stage6_pdbqt_files"


def safe_filename(name):
    """Same sanitization as Stage 5 -- must match exactly so we can find
    the SDF file Stage 5 wrote for each Ligand_Variant_ID."""
    invalid = '<>:"/\\|?*;'
    out = name
    for ch in invalid:
        out = out.replace(ch, "_")
    while "__" in out:
        out = out.replace("__", "_")
    return out.strip("_ ")


def load_stage5_summary(path):
    wb = openpyxl.load_workbook(path, data_only=False)
    ws = wb.active
    headers = [c.value for c in ws[1]]
    idx = {h: i for i, h in enumerate(headers)}
    rows = list(ws.iter_rows(min_row=2, values_only=True))
    out = []
    for r in rows:
        out.append({
            "Ligand_Variant_ID": r[idx["Ligand_Variant_ID"]],
            "Compound_Name": r[idx["Compound_Name"]],
            "Rollup_Status": r[idx["Rollup_Status"]],
        })
    return out


def convert_to_pdbqt(sdf_path):
    """
    Runs the full Meeko conversion for one SDF file.
    Returns a dict with the QC information and the PDBQT string (or None
    if conversion failed).
    """
    result = {
        "pdbqt_string": None,
        "is_ok": None,
        "error_msg": None,
        "expected_atom_count": None,
        "pdbqt_atom_count": None,
        "pdbqt_real_atom_count": None,
        "n_glue_pseudoatoms": None,
        "atom_count_match": None,
        "zero_charge_atoms": [],
        "torsion_tree_balanced": None,
        "qc_flags": [],
    }

    supplier = Chem.SDMolSupplier(sdf_path, removeHs=False)
    mol = supplier[0]
    if mol is None:
        result["qc_flags"].append("SDF_READ_FAILED")
        return result

    # Expected atom count: all heavy atoms + polar hydrogens (H attached to
    # N, O, S -- the kind Meeko keeps explicitly; nonpolar C-H hydrogens
    # get merged into their carbon per the merge_these_atom_types default)
    n_heavy = sum(1 for a in mol.GetAtoms() if a.GetAtomicNum() != 1)
    n_polar_h = 0
    for a in mol.GetAtoms():
        if a.GetAtomicNum() == 1:
            neighbor = a.GetNeighbors()[0]
            if neighbor.GetAtomicNum() in (7, 8, 16):  # N, O, S
                n_polar_h += 1
    result["expected_atom_count"] = n_heavy + n_polar_h

    try:
        prep = MoleculePreparation(
            charge_model='gasteiger',
            rigid_macrocycles=False,
            min_ring_size=7,
            max_ring_size=33,
        )
        setups = prep.prepare(mol)
    except Exception as e:
        result["qc_flags"].append(f"MEEKO_PREPARE_FAILED: {e}")
        return result

    if not setups:
        result["qc_flags"].append("MEEKO_PREPARE_FAILED: no setups returned")
        return result

    setup = setups[0]

    try:
        pdbqt_string, is_ok, error_msg = PDBQTWriterLegacy.write_string(setup)
    except Exception as e:
        result["qc_flags"].append(f"PDBQT_WRITE_EXCEPTION: {e}")
        return result

    result["is_ok"] = is_ok
    result["error_msg"] = error_msg
    if not is_ok:
        result["qc_flags"].append("PDBQT_FAILED")
        return result

    result["pdbqt_string"] = pdbqt_string
    atom_lines = [l for l in pdbqt_string.splitlines() if l.startswith(("ATOM", "HETATM"))]

    # --- QC: atom count ---
    # IMPORTANT: for any ligand with ring(s), Meeko must break at least one
    # bond per ring to represent the molecule as an acyclic torsion tree
    # (a tree, by definition, can't contain loops). At each break point, it
    # inserts a pair of "G" (glue) pseudo-atoms -- NOT real atoms -- that
    # hold the ring's geometry together during docking. These are expected,
    # correct additions for any polycyclic ligand (e.g. Allo-Aromadendrene's
    # fused ring system), identifiable by their AutoDock atom type ending
    # in "G" followed by a digit (e.g. "G0"). We count them separately and
    # exclude them from the "does atom count match the plain structure"
    # check, rather than incorrectly flagging every polycyclic ligand as a
    # mismatch.
    real_atom_lines = []
    glue_atom_lines = []
    for line in atom_lines:
        atom_type = line.split()[-1]
        if atom_type.startswith("G") and len(atom_type) > 1 and atom_type[1:].isdigit():
            glue_atom_lines.append(line)
        else:
            real_atom_lines.append(line)

    result["pdbqt_atom_count"] = len(atom_lines)
    result["pdbqt_real_atom_count"] = len(real_atom_lines)
    result["n_glue_pseudoatoms"] = len(glue_atom_lines)
    result["atom_count_match"] = (len(real_atom_lines) == result["expected_atom_count"])
    if not result["atom_count_match"]:
        result["qc_flags"].append("ATOM_COUNT_MISMATCH")

    # --- QC: zero Gasteiger charges ---
    # Glue pseudo-atoms are EXPECTED to show 0.000 charge by design (they
    # carry no real electron density) -- we only flag a REAL atom showing
    # an unexpected zero charge (the failure mode this check exists for,
    # per the receptor-prep Zn/Ca zeroing bug precedent).
    zero_charge_lines = []
    for line in real_atom_lines:
        parts = line.split()
        charge_str = parts[-2]
        try:
            charge_val = float(charge_str)
        except ValueError:
            continue
        if charge_val == 0.0:
            zero_charge_lines.append(line)
    result["zero_charge_atoms"] = zero_charge_lines
    if zero_charge_lines:
        result["qc_flags"].append("PDBQT_ZERO_CHARGE_DETECTED")

    # --- QC: torsion tree balance ---
    n_branch = pdbqt_string.count("\nBRANCH ") + (1 if pdbqt_string.startswith("BRANCH ") else 0)
    n_endbranch = pdbqt_string.count("ENDBRANCH")
    result["torsion_tree_balanced"] = (n_branch == n_endbranch)
    if not result["torsion_tree_balanced"]:
        result["qc_flags"].append("TORSION_TREE_UNBALANCED")

    return result


def main():
    print("=" * 70)
    print("STAGE 6 -- PDBQT Conversion (13-compound pilot, 27 variants)")
    print("=" * 70)

    stage5_rows = load_stage5_summary(STAGE5_XLSX)
    os.makedirs(PDBQT_OUTPUT_DIR, exist_ok=True)

    output_rows = []

    for row in stage5_rows:
        vid = row["Ligand_Variant_ID"]
        name = row["Compound_Name"]
        rollup = row["Rollup_Status"]

        print(f"\nProcessing: {vid}  ({name})")

        if rollup == "MANUAL_REVIEW":
            print(f"   SKIPPED -- Stage 5 rollup status was MANUAL_REVIEW, not converting.")
            output_rows.append({
                "Ligand_Variant_ID": vid, "Compound_Name": name,
                "PDBQT_is_ok": None, "Expected_Atom_Count": None,
                "PDBQT_Real_Atom_Count": None, "N_Glue_Pseudoatoms": None,
                "Atom_Count_Match": None,
                "Zero_Charge_Atoms_Found": None, "Torsion_Tree_Balanced": None,
                "QC_Flags": "SKIPPED_STAGE5_MANUAL_REVIEW", "Rollup_Status": "MANUAL_REVIEW",
            })
            continue

        sdf_path = os.path.join(SDF_INPUT_DIR, f"{safe_filename(vid)}.sdf")
        if not os.path.exists(sdf_path):
            print(f"   !!! SDF file not found: {sdf_path}")
            output_rows.append({
                "Ligand_Variant_ID": vid, "Compound_Name": name,
                "PDBQT_is_ok": None, "Expected_Atom_Count": None,
                "PDBQT_Real_Atom_Count": None, "N_Glue_Pseudoatoms": None,
                "Atom_Count_Match": None,
                "Zero_Charge_Atoms_Found": None, "Torsion_Tree_Balanced": None,
                "QC_Flags": "SDF_FILE_NOT_FOUND", "Rollup_Status": "MANUAL_REVIEW",
            })
            continue

        r = convert_to_pdbqt(sdf_path)

        print(f"   PDBQT is_ok: {r['is_ok']}")
        print(f"   Atom count: expected {r['expected_atom_count']} real atoms, got {r['pdbqt_real_atom_count']} real + {r['n_glue_pseudoatoms']} glue pseudo-atom(s) (match: {r['atom_count_match']})")
        print(f"   Zero-charge atoms found: {len(r['zero_charge_atoms'])}")
        print(f"   Torsion tree balanced: {r['torsion_tree_balanced']}")
        if r["qc_flags"]:
            print(f"   !!! QC FLAGS: {r['qc_flags']}")

        final_rollup = "PASS_CLEAN"
        if any(f.startswith(("PDBQT_FAILED", "MEEKO_PREPARE_FAILED", "PDBQT_WRITE_EXCEPTION",
                              "ATOM_COUNT_MISMATCH", "PDBQT_ZERO_CHARGE_DETECTED",
                              "TORSION_TREE_UNBALANCED", "SDF_READ_FAILED")) for f in r["qc_flags"]):
            final_rollup = "MANUAL_REVIEW"

        output_rows.append({
            "Ligand_Variant_ID": vid,
            "Compound_Name": name,
            "PDBQT_is_ok": r["is_ok"],
            "Expected_Atom_Count": r["expected_atom_count"],
            "PDBQT_Real_Atom_Count": r["pdbqt_real_atom_count"],
            "N_Glue_Pseudoatoms": r["n_glue_pseudoatoms"],
            "Atom_Count_Match": r["atom_count_match"],
            "Zero_Charge_Atoms_Found": len(r["zero_charge_atoms"]),
            "Torsion_Tree_Balanced": r["torsion_tree_balanced"],
            "QC_Flags": ", ".join(r["qc_flags"]) if r["qc_flags"] else "none",
            "Rollup_Status": final_rollup,
        })

        if r["pdbqt_string"] is not None and final_rollup == "PASS_CLEAN":
            pdbqt_path = os.path.join(PDBQT_OUTPUT_DIR, f"{safe_filename(vid)}.pdbqt")
            with open(pdbqt_path, "w") as f:
                f.write(r["pdbqt_string"])

    # -----------------------------------------------------------------
    out_wb = openpyxl.Workbook()
    ws = out_wb.active
    ws.title = "Stage6_PDBQT_Conversion"
    headers = [
        "Ligand_Variant_ID", "Compound_Name", "PDBQT_is_ok",
        "Expected_Atom_Count", "PDBQT_Real_Atom_Count", "N_Glue_Pseudoatoms",
        "Atom_Count_Match", "Zero_Charge_Atoms_Found", "Torsion_Tree_Balanced",
        "QC_Flags", "Rollup_Status",
    ]
    ws.append(headers)
    for row in output_rows:
        ws.append([row[h] for h in headers])
    out_wb.save(OUTPUT_XLSX)

    n_pass = sum(1 for r in output_rows if r["Rollup_Status"] == "PASS_CLEAN")
    n_manual = sum(1 for r in output_rows if r["Rollup_Status"] == "MANUAL_REVIEW")

    print("\n" + "=" * 70)
    print(f"DONE. Wrote {OUTPUT_XLSX}")
    print(f"  PDBQT files saved to: {PDBQT_OUTPUT_DIR}/")
    print(f"  PASS_CLEAN: {n_pass}   MANUAL_REVIEW: {n_manual}")
    print("=" * 70)


if __name__ == "__main__":
    main()
