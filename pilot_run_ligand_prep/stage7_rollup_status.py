"""
Stage 7 -- Rollup Status
Ligand Preparation Pipeline | 13-compound pilot batch (27 ligand variants)
RUN THIS SCRIPT IN: pymol-env

WHAT THIS SCRIPT DOES (plain language):

Every stage so far has generated its own independent QC flags:
  - Stage 4 carries forward each variant's protonation-stage rollup status
    (PASS_CLEAN or PASS_WITH_FLAGS for MULTIPLE_PROTONATION_STATES cases)
  - Stage 5 flags anything to do with 3D embedding, optimization
    convergence, and post-3D stereochemistry verification
  - Stage 6 flags anything to do with PDBQT conversion, atom counts, and
    charges

This script does NOT do any new chemistry -- it just reads all three of
those outputs, keyed by Ligand_Variant_ID, and combines them into ONE
final verdict per variant. This is the single number that actually
matters for deciding whether a variant is trustworthy enough to send to
docking: PASS_CLEAN, PASS_WITH_FLAGS, MANUAL_REVIEW, or FAILED.

The combination rule (worst-flag-wins, per the frozen spec's Stage 7
definition):
  - If ANY stage flagged this variant MANUAL_REVIEW or FAILED, the final
    rollup is MANUAL_REVIEW (or FAILED, if any stage used that specific
    word) -- a variant is only as trustworthy as its weakest link.
  - Else, if ANY stage flagged this variant PASS_WITH_FLAGS (something
    noteworthy happened, but didn't invalidate the result -- e.g. multiple
    protonation states retained), the final rollup is PASS_WITH_FLAGS.
  - Only if EVERY stage came back completely clean does the variant get
    the final PASS_CLEAN verdict.

Every individual flag from every stage is also carried forward in full
(not just the final verdict) -- so if a variant needs manual review later,
whoever's looking at it doesn't have to go back and re-run three earlier
scripts to find out why.

OUTPUT: Stage7_Pilot_Rollup_Status.xlsx -- one row per Ligand_Variant_ID,
with every stage's individual flags preserved plus the final combined
Rollup_Status.
"""

import openpyxl

STAGE4_PATH = "Stage4_Pilot_Ligand_Variants.xlsx"
STAGE5_PATH = "Stage5_Pilot_3D_Structures.xlsx"
STAGE6_PATH = "Stage6_Pilot_PDBQT_Conversion.xlsx"
OUTPUT_PATH = "Stage7_Pilot_Rollup_Status.xlsx"


def load_sheet_as_dicts(path, key_col):
    wb = openpyxl.load_workbook(path, data_only=False)
    ws = wb.active
    headers = [c.value for c in ws[1]]
    idx = {h: i for i, h in enumerate(headers)}
    rows = list(ws.iter_rows(min_row=2, values_only=True))
    out = {}
    for r in rows:
        key = r[idx[key_col]]
        out[key] = {h: r[idx[h]] for h in headers}
    return out


def combine_rollup(stage_statuses):
    """
    stage_statuses: list of rollup-status strings from each stage that
    ran for this variant (some may be None if a stage didn't apply).
    Returns the single combined verdict, worst-flag-wins.
    """
    non_null = [s for s in stage_statuses if s is not None]
    if any(s == "FAILED" for s in non_null):
        return "FAILED"
    if any(s == "MANUAL_REVIEW" for s in non_null):
        return "MANUAL_REVIEW"
    if any(s == "PASS_WITH_FLAGS" for s in non_null):
        return "PASS_WITH_FLAGS"
    return "PASS_CLEAN"


def main():
    print("=" * 70)
    print("STAGE 7 -- Rollup Status (13-compound pilot, 27 variants)")
    print("=" * 70)

    stage4 = load_sheet_as_dicts(STAGE4_PATH, "Ligand_Variant_ID")
    stage5 = load_sheet_as_dicts(STAGE5_PATH, "Ligand_Variant_ID")
    stage6 = load_sheet_as_dicts(STAGE6_PATH, "Ligand_Variant_ID")

    all_variant_ids = list(stage4.keys())  # Stage 4 is the authoritative variant list
    print(f"\nFound {len(all_variant_ids)} ligand variants from Stage 4.")

    output_rows = []
    for vid in all_variant_ids:
        s4 = stage4.get(vid, {})
        s5 = stage5.get(vid, {})
        s6 = stage6.get(vid, {})

        stage3_status = s4.get("Protonation_Rollup_Status")
        stage5_status = s5.get("Rollup_Status")
        stage6_status = s6.get("Rollup_Status")

        final_rollup = combine_rollup([stage3_status, stage5_status, stage6_status])

        all_flags = []
        for label, status, flags in [
            ("Stage3", stage3_status, None),
            ("Stage5", stage5_status, s5.get("QC_Flags")),
            ("Stage6", stage6_status, s6.get("QC_Flags")),
        ]:
            if flags and flags != "none":
                all_flags.append(f"{label}:{flags}")
        all_flags_str = "; ".join(all_flags) if all_flags else "none"

        print(f"\n{vid}  ({s4.get('Compound_Name')})")
        print(f"   Stage3 protonation status: {stage3_status}")
        print(f"   Stage5 status: {stage5_status}  |  flags: {s5.get('QC_Flags')}")
        print(f"   Stage6 status: {stage6_status}  |  flags: {s6.get('QC_Flags')}")
        print(f"   >>> FINAL ROLLUP: {final_rollup}")

        output_rows.append({
            "Ligand_Variant_ID": vid,
            "Compound_Name": s4.get("Compound_Name"),
            "Final_SMILES": s4.get("Final_SMILES"),
            "Transform_Chain": s4.get("Transform_Chain"),
            "Stage3_Protonation_Rollup": stage3_status,
            "Stage5_Rollup": stage5_status,
            "Stage5_QC_Flags": s5.get("QC_Flags"),
            "Stage6_Rollup": stage6_status,
            "Stage6_QC_Flags": s6.get("QC_Flags"),
            "All_Flags_Combined": all_flags_str,
            "Final_Rollup_Status": final_rollup,
        })

    # -----------------------------------------------------------------
    out_wb = openpyxl.Workbook()
    ws = out_wb.active
    ws.title = "Stage7_Rollup_Status"
    headers = [
        "Ligand_Variant_ID", "Compound_Name", "Final_SMILES", "Transform_Chain",
        "Stage3_Protonation_Rollup", "Stage5_Rollup", "Stage5_QC_Flags",
        "Stage6_Rollup", "Stage6_QC_Flags", "All_Flags_Combined",
        "Final_Rollup_Status",
    ]
    ws.append(headers)
    for row in output_rows:
        ws.append([row[h] for h in headers])
    out_wb.save(OUTPUT_PATH)

    n_clean = sum(1 for r in output_rows if r["Final_Rollup_Status"] == "PASS_CLEAN")
    n_flags = sum(1 for r in output_rows if r["Final_Rollup_Status"] == "PASS_WITH_FLAGS")
    n_manual = sum(1 for r in output_rows if r["Final_Rollup_Status"] == "MANUAL_REVIEW")
    n_failed = sum(1 for r in output_rows if r["Final_Rollup_Status"] == "FAILED")

    print("\n" + "=" * 70)
    print(f"DONE. Wrote {OUTPUT_PATH}")
    print(f"  PASS_CLEAN: {n_clean}   PASS_WITH_FLAGS: {n_flags}   "
          f"MANUAL_REVIEW: {n_manual}   FAILED: {n_failed}")
    print(f"  Total variants: {len(output_rows)}")
    print("=" * 70)


if __name__ == "__main__":
    main()
