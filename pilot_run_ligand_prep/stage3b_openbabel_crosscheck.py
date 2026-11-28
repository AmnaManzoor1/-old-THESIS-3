"""
Stage 3b -- Protonation Cross-Check with Open Babel (CLI)
Ligand Preparation Pipeline | 13-compound pilot batch
RUN THIS SCRIPT IN: pymol-env

WHAT THIS SCRIPT DOES (plain language):

This is the independent second opinion on protonation state, using a
completely different tool (Open Babel) than Stage 3a (Dimorphite-DL). The
idea is the same reason a lab experiment gets replicated with a different
instrument: if two independently-built tools agree, that's a much stronger
signal than one tool's opinion alone.

Per the frozen spec, we call Open Babel's COMMAND-LINE tool (`obabel.exe`),
not its Python bindings (`pybel`) -- your Environment_Setup_Log recorded
that `pybel` showed intermittent Windows DLL loading failures on this
machine, while the CLI tool was consistently stable across ten repeat
tests. So this script runs `obabel` as an external program via Python's
`subprocess` module, rather than importing it as a Python library.

The `-p 7.4` flag tells Open Babel: "add/remove hydrogens as if this
molecule were at pH 7.4" (a single fixed physiological pH point, unlike
Dimorphite-DL which searches a pH window and can return multiple states).

THE WINDOWS POPUP ISSUE:
Your Environment_Setup_Log documented a known problem: a missing DLL
dependency can make Windows pop up a blocking "Entry Point Not Found"-style
dialog that FREEZES the script until someone manually clicks OK -- fatal
for an unattended run through all 456 compounds later. The line
`ctypes.windll.kernel32.SetErrorMode(...)` near the top of this script
tells Windows to never show that popup, and instead let any DLL failure
surface as a normal, catchable Python error. This only does anything on
Windows; on other operating systems that line is skipped automatically.

OUTPUT: stage3b_openbabel_output.csv
Columns: Source_IMPHY_IDs, Compound_Name, Parent_SMILES, OpenBabel_State,
OpenBabel_Status
"""

import sys
import csv
import subprocess

# --- Windows popup suppression (per Environment_Setup_Log finding) ---
if sys.platform == "win32":
    import ctypes
    # SEM_FAILCRITICALERRORS (0x0001) | SEM_NOOPENFILEERRORBOX (0x0002)
    ctypes.windll.kernel32.SetErrorMode(0x0001 | 0x0002)
    print("Windows error-dialog suppression enabled (SetErrorMode).")
else:
    print("Not running on Windows -- SetErrorMode skip (not needed on this OS).")

# Same 13 compounds, same parent SMILES as Stage 3a -- must match exactly
# so the two tools are being asked about the identical starting structure.
PILOT_COMPOUNDS = [
    {"Source_IMPHY_IDs": "Curcuma longa:IMPHY011392", "Compound_Name": "3-Carene",
     "Parent_SMILES": "CC1=CCC2C(C1)C2(C)C"},
    {"Source_IMPHY_IDs": "Nigella sativa:IMPHY003567; Curcuma longa:IMPHY003567", "Compound_Name": "alpha-Fenchene",
     "Parent_SMILES": "C=C1CC2C(C1CC2)(C)C"},
    {"Source_IMPHY_IDs": "Azadirachta indica:IMPHY013953", "Compound_Name": "6-Hydroxycyclohexa-2,4-dien-1-one",
     "Parent_SMILES": "OC1C=CC=CC1=O"},
    {"Source_IMPHY_IDs": "Nigella sativa:IMPHY013977", "Compound_Name": "p-Mentha-1,5,8-triene",
     "Parent_SMILES": "CC1=CCC(C=C1)C(=C)C"},
    {"Source_IMPHY_IDs": "Curcuma longa:IMPHY016012; Azadirachta indica:IMPHY016012", "Compound_Name": "Allo-Aromadendrene",
     "Parent_SMILES": "C[C@@H]1CC[C@H]2[C@@H]1C1C(C1(C)C)CCC2=C"},
    {"Source_IMPHY_IDs": "Nigella sativa:IMPHY015127", "Compound_Name": "alpha-Fenchyl alcohol",
     "Parent_SMILES": "O[C@@H]1C2(C)CCC(C1(C)C)C2"},
    {"Source_IMPHY_IDs": "Azadirachta indica:IMPHY014892", "Compound_Name": "D-Glucosamine",
     "Parent_SMILES": "OC[C@H]1OC(O)[C@@H]([C@H]([C@@H]1O)O)N"},
    {"Source_IMPHY_IDs": "Azadirachta indica:IMPHY004235", "Compound_Name": "D-Glucuronic Acid",
     "Parent_SMILES": "OC1O[C@H](C(=O)O)[C@H]([C@@H]([C@H]1O)O)O"},
    {"Source_IMPHY_IDs": "Azadirachta indica:IMPHY006221", "Compound_Name": "Tiglic acid",
     "Parent_SMILES": r"C/C=C(\C)C(=O)O"},
    {"Source_IMPHY_IDs": "Nigella sativa:IMPHY007357", "Compound_Name": "Nicotinic acid",
     "Parent_SMILES": "OC(=O)c1cccnc1"},
    {"Source_IMPHY_IDs": "Azadirachta indica:IMPHY006652", "Compound_Name": "Norvaline",
     "Parent_SMILES": "CCC[C@@H](C(=O)O)N"},
    {"Source_IMPHY_IDs": "Nigella sativa:IMPHY002053", "Compound_Name": "D-arabinonic acid",
     "Parent_SMILES": "OC[C@H]([C@H]([C@@H](C(=O)O)O)O)O"},
    {"Source_IMPHY_IDs": "Azadirachta indica:IMPHY010554", "Compound_Name": "Salannin",
     "Parent_SMILES": "COC(=O)C[C@@H]1[C@@]2(C)[C@@H](OC(=O)/C(=C/C)/C)C[C@H]([C@@]3([C@@H]2[C@H]([C@@H]2[C@@]1(C)C1=C(C)[C@@H](C[C@H]1O2)c1ccoc1)OC3)C)OC(=O)C"},
]

OUTPUT_PATH = "stage3b_openbabel_output.csv"


def run_obabel_protonation(smiles):
    """
    Calls the obabel command-line tool to protonate a SMILES at pH 7.4.
    Returns (output_smiles_or_None, status_string).
    Uses subprocess with a timeout so a hung process can't freeze the
    whole batch run.
    """
    try:
        result = subprocess.run(
            ["obabel", "-:" + smiles, "-osmi", "-p", "7.4"],
            capture_output=True,
            text=True,
            timeout=30,
        )
    except FileNotFoundError:
        return None, "OBABEL_NOT_FOUND"
    except subprocess.TimeoutExpired:
        return None, "OBABEL_TIMEOUT"
    except Exception as e:
        return None, f"OBABEL_ERROR: {e}"

    if result.returncode != 0:
        return None, f"OBABEL_NONZERO_EXIT: {result.stderr.strip()[:200]}"

    output_smi = result.stdout.strip().split()[0] if result.stdout.strip() else None
    if not output_smi:
        return None, "OBABEL_EMPTY_OUTPUT"

    return output_smi, "OK"


def main():
    print("=" * 70)
    print("STAGE 3b -- Open Babel Protonation Cross-Check (13-compound pilot)")
    print("Running in: pymol-env")
    print("=" * 70)

    rows = []
    for c in PILOT_COMPOUNDS:
        name = c["Compound_Name"]
        smi = c["Parent_SMILES"]
        print(f"\nProcessing: {name}")
        print(f"   Parent SMILES: {smi}")

        out_smi, status = run_obabel_protonation(smi)
        print(f"   Open Babel result: {out_smi}   [{status}]")

        rows.append({
            "Source_IMPHY_IDs": c["Source_IMPHY_IDs"],
            "Compound_Name": name,
            "Parent_SMILES": smi,
            "OpenBabel_State": out_smi or "",
            "OpenBabel_Status": status,
        })

    with open(OUTPUT_PATH, "w", newline="", encoding="utf-8") as f:
        writer = csv.DictWriter(f, fieldnames=[
            "Source_IMPHY_IDs", "Compound_Name", "Parent_SMILES",
            "OpenBabel_State", "OpenBabel_Status",
        ])
        writer.writeheader()
        writer.writerows(rows)

    print("\n" + "=" * 70)
    print(f"DONE. Wrote {OUTPUT_PATH}")
    print("Next: run stage3c_compare_and_flag.py (also in pymol-env) with both CSVs present.")
    print("=" * 70)


if __name__ == "__main__":
    main()
