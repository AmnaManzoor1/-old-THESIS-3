"""
Stage 3c -- Compare Dimorphite-DL vs Open Babel & Apply QC Flags
Ligand Preparation Pipeline | 13-compound pilot batch
RUN THIS SCRIPT IN: pymol-env

WHAT THIS SCRIPT DOES (plain language):

This is where the two independent protonation predictions from Stage 3a
(Dimorphite-DL) and Stage 3b (Open Babel) actually get compared, following
the exact QC logic written into the frozen spec:

  - If Dimorphite-DL returned exactly ONE protonation state for a compound:
    we check whether Open Babel's single answer has the SAME NET FORMAL
    CHARGE. If yes -> PASS_CLEAN. If the charges don't match -> that's a
    real disagreement between two tools -> PROTONATION_TOOL_DISAGREEMENT,
    which per spec goes to manual review.

  - If Dimorphite-DL returned MORE THAN ONE state (an ambiguous pKa near
    the physiological window): we keep every state Dimorphite-DL gave us
    as a separate variant -- we never guess which one is "right", since
    Dimorphite-DL itself gives no population fraction to justify picking
    one. We flag this MULTIPLE_PROTONATION_STATES so it's visible, and we
    separately check whether Open Babel's single answer's formal charge
    matches ANY of the retained Dimorphite states -- useful context, but
    it does NOT cause us to discard any of Dimorphite's states.

  - If Dimorphite-DL threw an exception in Stage 3a (0 states, status
    PROTONATION_FAILED): per spec, there is NO automatic fallback of any
    kind -- not even to the neutral input SMILES. This goes straight to
    MANUAL_REVIEW, full stop. A human decides what happens next, not the
    script.

"Net formal charge" is computed by adding up the +1/-1/etc. charge marked
on every atom in the SMILES (RDKit does this directly) -- it's a simple,
unambiguous number to compare, and it's what the frozen spec asks for
specifically in the single-state case.

INPUT: stage3a_dimorphite_output.csv, stage3b_openbabel_output.csv
(both must be in the same folder as this script)

OUTPUT: Stage3_Pilot_Protonation.xlsx
One row per compound, with every retained protonation-state variant listed,
a QC flag, and the rollup status for that compound's protonation stage.
"""

import csv
import openpyxl
from rdkit import Chem

DIMORPHITE_CSV = "stage3a_dimorphite_output.csv"
OPENBABEL_CSV = "stage3b_openbabel_output.csv"
OUTPUT_PATH = "Stage3_Pilot_Protonation.xlsx"


def read_csv_as_dict(path, key_field="Compound_Name"):
    with open(path, newline="", encoding="utf-8") as f:
        reader = csv.DictReader(f)
        return {row[key_field]: row for row in reader}


def net_formal_charge(smiles):
    """Returns the sum of formal charges over all atoms in a SMILES, or
    None if the SMILES doesn't parse."""
    mol = Chem.MolFromSmiles(smiles)
    if mol is None:
        return None
    return sum(atom.GetFormalCharge() for atom in mol.GetAtoms())


def main():
    print("=" * 70)
    print("STAGE 3c -- Compare Dimorphite-DL vs Open Babel, apply QC flags")
    print("Running in: pymol-env")
    print("=" * 70)

    dimorphite = read_csv_as_dict(DIMORPHITE_CSV)
    openbabel = read_csv_as_dict(OPENBABEL_CSV)

    if set(dimorphite.keys()) != set(openbabel.keys()):
        print("!!! WARNING: the two input files don't cover the same compound set.")
        print("   In Dimorphite output only:", set(dimorphite) - set(openbabel))
        print("   In Open Babel output only:", set(openbabel) - set(dimorphite))
        print("Stopping so we can look into this rather than proceeding with mismatched data.")
        raise SystemExit(1)

    output_rows = []

    for name, d_row in dimorphite.items():
        ob_row = openbabel[name]
        imphy_id = d_row["Source_IMPHY_IDs"]
        parent_smiles = d_row["Parent_SMILES"]

        print(f"\nProcessing: {name}  ({imphy_id})")

        dimorphite_status = d_row["Dimorphite_Status"]
        dimorphite_states = [s for s in d_row["Dimorphite_States"].split(" | ") if s]
        ob_state = ob_row["OpenBabel_State"]
        ob_status = ob_row["OpenBabel_Status"]

        print(f"   Dimorphite-DL: {dimorphite_status}, {len(dimorphite_states)} state(s)")
        for s in dimorphite_states:
            print(f"      {s}")
        print(f"   Open Babel: {ob_status}, state = {ob_state}")

        # --- Case 1: Dimorphite-DL failed outright ---
        if dimorphite_status == "PROTONATION_FAILED" or not dimorphite_states:
            print("   -> PROTONATION_FAILED. No automatic fallback per frozen spec. MANUAL_REVIEW.")
            output_rows.append({
                "Source_IMPHY_IDs": imphy_id,
                "Compound_Name": name,
                "Parent_SMILES": parent_smiles,
                "Protonation_Variant_Tag": None,
                "Protonated_SMILES": None,
                "Net_Formal_Charge": None,
                "OpenBabel_State": ob_state,
                "OpenBabel_Net_Formal_Charge": net_formal_charge(ob_state) if ob_state else None,
                "QC_Flag": "PROTONATION_FAILED",
                "Rollup_Status": "MANUAL_REVIEW",
            })
            continue

        ob_charge = net_formal_charge(ob_state) if (ob_state and ob_status == "OK") else None

        # --- Case 2: Dimorphite-DL returned exactly one state ---
        if len(dimorphite_states) == 1:
            d_smi = dimorphite_states[0]
            d_charge = net_formal_charge(d_smi)

            if ob_charge is None:
                print(f"   -> Open Babel status was '{ob_status}', no usable charge to compare. MANUAL_REVIEW.")
                qc_flag = "PROTONATION_TOOL_DISAGREEMENT"
                rollup = "MANUAL_REVIEW"
            elif d_charge == ob_charge:
                print(f"   -> Single state, charges match ({d_charge}). PASS_CLEAN.")
                qc_flag = "PASS_CLEAN"
                rollup = "PASS_CLEAN"
            else:
                print(f"   -> Single state, charge MISMATCH (Dimorphite={d_charge}, OpenBabel={ob_charge}). MANUAL_REVIEW.")
                qc_flag = "PROTONATION_TOOL_DISAGREEMENT"
                rollup = "MANUAL_REVIEW"

            output_rows.append({
                "Source_IMPHY_IDs": imphy_id,
                "Compound_Name": name,
                "Parent_SMILES": parent_smiles,
                "Protonation_Variant_Tag": "P1",
                "Protonated_SMILES": d_smi,
                "Net_Formal_Charge": d_charge,
                "OpenBabel_State": ob_state,
                "OpenBabel_Net_Formal_Charge": ob_charge,
                "QC_Flag": qc_flag,
                "Rollup_Status": rollup,
            })

        # --- Case 3: Dimorphite-DL returned multiple states ---
        else:
            # IMPORTANT: Dimorphite-DL's internal ordering of multiple
            # states is NOT guaranteed stable across environments/runs --
            # confirmed empirically (same two states, opposite order,
            # between two independent runs of this pipeline on D-Glucosamine,
            # Nicotinic acid, and Norvaline). Since the P1/P2 tag becomes
            # part of the permanent Ligand_Variant_ID in Stage 4, we sort
            # states into a fixed, deterministic order (alphabetically by
            # SMILES string) before assigning tags, so the same chemical
            # variant always gets the same tag regardless of which machine
            # or run produced it.
            dimorphite_states = sorted(dimorphite_states)

            print(f"   -> {len(dimorphite_states)} states retained (MULTIPLE_PROTONATION_STATES).")
            print(f"      (states sorted alphabetically by SMILES for deterministic P1/P2 tagging)")
            charges = [net_formal_charge(s) for s in dimorphite_states]
            ob_matches_any = (ob_charge is not None) and (ob_charge in charges)
            print(f"      Dimorphite charges: {charges}")
            print(f"      Open Babel charge {ob_charge} matches one of these: {ob_matches_any}")

            for i, (d_smi, d_charge) in enumerate(zip(dimorphite_states, charges), start=1):
                output_rows.append({
                    "Source_IMPHY_IDs": imphy_id,
                    "Compound_Name": name,
                    "Parent_SMILES": parent_smiles,
                    "Protonation_Variant_Tag": f"P{i}",
                    "Protonated_SMILES": d_smi,
                    "Net_Formal_Charge": d_charge,
                    "OpenBabel_State": ob_state,
                    "OpenBabel_Net_Formal_Charge": ob_charge,
                    "QC_Flag": "MULTIPLE_PROTONATION_STATES"
                                + ("" if ob_matches_any else " + OPENBABEL_NO_MATCH"),
                    "Rollup_Status": "PASS_WITH_FLAGS",
                })

    # -----------------------------------------------------------------
    out_wb = openpyxl.Workbook()
    ws = out_wb.active
    ws.title = "Stage3_Protonation"
    headers = [
        "Source_IMPHY_IDs", "Compound_Name", "Parent_SMILES",
        "Protonation_Variant_Tag", "Protonated_SMILES", "Net_Formal_Charge",
        "OpenBabel_State", "OpenBabel_Net_Formal_Charge",
        "QC_Flag", "Rollup_Status",
    ]
    ws.append(headers)
    for row in output_rows:
        ws.append([row[h] for h in headers])
    out_wb.save(OUTPUT_PATH)

    n_pass_clean = sum(1 for r in output_rows if r["Rollup_Status"] == "PASS_CLEAN")
    n_pass_flags = sum(1 for r in output_rows if r["Rollup_Status"] == "PASS_WITH_FLAGS")
    n_manual = sum(1 for r in output_rows if r["Rollup_Status"] == "MANUAL_REVIEW")

    print("\n" + "=" * 70)
    print(f"DONE. Wrote {OUTPUT_PATH}")
    print(f"  Total protonation-variant rows: {len(output_rows)}")
    print(f"  PASS_CLEAN: {n_pass_clean}   PASS_WITH_FLAGS: {n_pass_flags}   MANUAL_REVIEW: {n_manual}")
    print("=" * 70)


if __name__ == "__main__":
    main()
