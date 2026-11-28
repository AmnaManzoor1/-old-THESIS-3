"""
Docking Integration Test -- 3 Selected Pilot Ligands
RUN THIS SCRIPT IN: pymol-env (or wherever your `vina` command-line tool
is installed -- per your Environment_Setup_Log, AutoDock Vina is already
installed and verified on this machine)

WHAT THIS SCRIPT DOES (plain language):

Everything up to now has validated the LIGAND PREP pipeline in isolation
-- we've never actually confirmed the output works when it meets your
prepared receptor in real docking. This script closes that gap by
running real AutoDock Vina docking on 3 representative ligands from the
pilot, chosen specifically to stress-test different parts of the pipeline:

  1. Tiglic acid (Azadirachta indica:IMPHY006221_S1_P1) -- the simplest
     case: small, rigid, single protonation state. If anything is wrong
     with the basic file handoff, this is where it would show up most
     clearly, with the fewest confounding factors.

  2. Salannin (Azadirachta indica:IMPHY010554_S1_P1) -- the most complex
     and flexible ligand in the pilot, and the one that exercises Meeko's
     "glue pseudo-atom" ring-closure handling we just discussed. This
     tests whether that mechanism actually works correctly inside real
     Vina docking, not just that it produces a well-formed file.

  3. BOTH Nicotinic acid variants (Nigella sativa:IMPHY007357_S1_P1 and
     _S1_P2) -- the neutral-pyridine and protonated-pyridinium forms.
     Docking both and comparing scores is a real test of whether the
     PASS_WITH_FLAGS protonation-state handling actually produces
     meaningfully different, sensible results, not just different files.

For each ligand, Vina is run with the exact docking box already defined
during your receptor prep:
    center: (-8.04, 18.68, 37.03)
    size:   (21, 26, 26) Angstroms

Vina's output includes a "best pose" binding affinity score (in kcal/mol,
more negative = predicted stronger binding) plus several alternative poses
ranked by score. This script extracts just the best score per ligand into
a simple summary table -- full pose files are also saved for you to
inspect in PyMOL/ChimeraX if you want to look at the actual docked
geometry.

BEFORE RUNNING: edit RECEPTOR_PATH below to point to your actual
1SAT_receptor_final.pdbqt file location.
"""

import os
import re
import subprocess

RECEPTOR_PATH = r"C:\PrtA_docking\receptors\1SAT_receptor_final.pdbqt"
LIGAND_DIR = r"stage6_pdbqt_files"
OUTPUT_DIR = r"docking_test_results"

# If 'vina' isn't on your system PATH, replace this with the FULL path to
# vina.exe, e.g.:
#   VINA_EXECUTABLE = r"C:\Program Files (x86)\The Scripps Research Institute\Vina\vina.exe"
# Easiest fix instead: conda activate pymol-env && conda install -c conda-forge vina -y
VINA_EXECUTABLE = r"C:\Users\amnam\Desktop\pilot_run\vina_1.2.7_win.exe"

BOX_CENTER = (-8.04, 18.68, 37.03)
BOX_SIZE = (21, 26, 26)

# The 3 test ligands (4 files, since Nicotinic acid contributes 2 states).
# These filenames must match exactly what Stage 6 wrote -- check your
# stage6_pdbqt_files/ folder if any of these don't match on your machine.
TEST_LIGANDS = [
    "Azadirachta indica_IMPHY006221_S1_P1.pdbqt",        # Tiglic acid
    "Azadirachta indica_IMPHY010554_S1_P1.pdbqt",        # Salannin
    "Nigella sativa_IMPHY007357_S1_P1.pdbqt",            # Nicotinic acid, protonated pyridinium
    "Nigella sativa_IMPHY007357_S1_P2.pdbqt",            # Nicotinic acid, neutral pyridine
]


def run_vina(receptor, ligand, out_path, log_path):
    cmd = [
        VINA_EXECUTABLE,
        "--receptor", receptor,
        "--ligand", ligand,
        "--center_x", str(BOX_CENTER[0]),
        "--center_y", str(BOX_CENTER[1]),
        "--center_z", str(BOX_CENTER[2]),
        "--size_x", str(BOX_SIZE[0]),
        "--size_y", str(BOX_SIZE[1]),
        "--size_z", str(BOX_SIZE[2]),
        "--out", out_path,
    ]
    result = subprocess.run(cmd, capture_output=True, text=True, timeout=600)
    with open(log_path, "w") as f:
        f.write(result.stdout)
        f.write(result.stderr)
    return result.returncode, result.stdout, result.stderr


def extract_best_score(vina_stdout):
    """
    Vina's stdout includes a results table like:
        -----+------------+----------+----------
           1       -5.234      0.000      0.000
           2       -4.981      1.203      2.145
    We want the score from row 1 (the best pose).
    """
    for line in vina_stdout.splitlines():
        m = re.match(r"^\s*1\s+(-?\d+\.?\d*)", line)
        if m:
            return float(m.group(1))
    return None


def main():
    print("=" * 70)
    print("DOCKING INTEGRATION TEST -- 3 selected pilot ligands (4 files)")
    print("=" * 70)

    if not os.path.exists(RECEPTOR_PATH):
        print(f"\n!!! Receptor file not found at: {RECEPTOR_PATH}")
        print("Edit RECEPTOR_PATH at the top of this script to point to your")
        print("actual 1SAT_receptor_final.pdbqt location, then re-run.")
        return

    os.makedirs(OUTPUT_DIR, exist_ok=True)

    results = []
    for lig_filename in TEST_LIGANDS:
        lig_path = os.path.join(LIGAND_DIR, lig_filename)
        print(f"\nDocking: {lig_filename}")

        if not os.path.exists(lig_path):
            print(f"   !!! Ligand file not found: {lig_path}")
            results.append((lig_filename, None, "FILE_NOT_FOUND"))
            continue

        base = os.path.splitext(lig_filename)[0]
        out_path = os.path.join(OUTPUT_DIR, f"{base}_docked.pdbqt")
        log_path = os.path.join(OUTPUT_DIR, f"{base}_vina_log.txt")

        try:
            returncode, stdout, stderr = run_vina(RECEPTOR_PATH, lig_path, out_path, log_path)
        except FileNotFoundError:
            print("   !!! 'vina' command not found. Is AutoDock Vina on your PATH?")
            results.append((lig_filename, None, "VINA_NOT_FOUND"))
            continue
        except subprocess.TimeoutExpired:
            print("   !!! Vina timed out after 10 minutes.")
            results.append((lig_filename, None, "TIMEOUT"))
            continue

        if returncode != 0:
            print(f"   !!! Vina exited with error code {returncode}")
            print(f"   stderr: {stderr[:300]}")
            results.append((lig_filename, None, f"VINA_ERROR_{returncode}"))
            continue

        best_score = extract_best_score(stdout)
        print(f"   Best binding affinity: {best_score} kcal/mol")
        results.append((lig_filename, best_score, "OK"))

    print("\n" + "=" * 70)
    print("SUMMARY")
    print("=" * 70)
    for lig, score, status in results:
        print(f"  {lig:55s} {str(score):>10s}   {status}")
    print("=" * 70)
    print(f"\nFull pose files and Vina logs saved to: {OUTPUT_DIR}/")


if __name__ == "__main__":
    main()
