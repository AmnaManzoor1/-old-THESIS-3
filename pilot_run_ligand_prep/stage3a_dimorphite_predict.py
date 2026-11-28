"""
Stage 3a -- Protonation Prediction with Dimorphite-DL
Ligand Preparation Pipeline | 13-compound pilot batch
RUN THIS SCRIPT IN: dimorphite-env

WHAT THIS SCRIPT DOES (plain language):

Dimorphite-DL looks at each compound's parent 2D structure (not the
stereoisomers from Stage 2 -- protonation state doesn't depend on which
stereoisomer you're looking at, so per the frozen spec this runs ONCE per
compound, on the parent SMILES) and predicts which ionization state(s) it
would actually be in around physiological pH.

In plain terms: some functional groups (carboxylic acids, amines, etc.)
can gain or lose a proton (H+) depending on the surrounding pH. A
carboxylic acid (-COOH) tends to lose its proton and become negatively
charged (-COO-) around neutral pH; an amine (-NH2) tends to pick one up
and become positively charged (-NH3+). Getting this right matters for
docking because the real electrostatic charge on the molecule changes how
it fits into and interacts with the protein's active site.

Dimorphite-DL doesn't just give one answer -- for a molecule with an
ambiguous pKa sitting right in the middle of the tested pH window, it can
return MULTIPLE plausible protonation states, with no ranking or
probability given (the tool doesn't claim to know which one is more
common). Per the frozen spec, we keep every state it returns as a
separate variant -- we don't quietly pick one.

WHY THIS RUNS IN A SEPARATE ENVIRONMENT:
Dimorphite-DL hard-pins an older RDKit version, incompatible with the
2026.03.5 RDKit used everywhere else in this pipeline. Running it in its
own isolated dimorphite-env avoids silently downgrading RDKit under the
rest of the pipeline. This script therefore only imports dimorphite_dl --
nothing from the main pymol-env toolchain -- and communicates results via
a plain text/CSV file that Stage 3c (run later, in pymol-env) will read.

OUTPUT: stage3a_dimorphite_output.csv
Columns: Source_IMPHY_IDs, Compound_Name, Parent_SMILES, Dimorphite_States
(Dimorphite_States is a single cell containing all predicted SMILES states,
separated by " | ", since a compound can have more than one)
"""

import csv
from dimorphite_dl import protonate_smiles

# Parent SMILES for the 13 pilot compounds, taken directly from
# Master_Library_Compiled.xlsx (same source used in Stage 1 and Stage 2).
# Hardcoded here (rather than read from the xlsx) because openpyxl is not
# installed in dimorphite-env, and we want this environment to depend on
# nothing beyond dimorphite_dl itself.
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

OUTPUT_PATH = "stage3a_dimorphite_output.csv"


def main():
    print("=" * 70)
    print("STAGE 3a -- Dimorphite-DL Protonation Prediction (13-compound pilot)")
    print("Running in: dimorphite-env")
    print("=" * 70)

    rows = []
    for c in PILOT_COMPOUNDS:
        name = c["Compound_Name"]
        smi = c["Parent_SMILES"]
        print(f"\nProcessing: {name}")
        print(f"   Parent SMILES: {smi}")

        try:
            states = protonate_smiles(
                smi,
                ph_min=6.4,
                ph_max=8.4,
                precision=1.0,
                max_variants=128,
            )
        except Exception as e:
            print(f"   !!! Dimorphite-DL EXCEPTION: {e}")
            print("   Per frozen spec: no automatic fallback. Flagging PROTONATION_FAILED.")
            rows.append({
                "Source_IMPHY_IDs": c["Source_IMPHY_IDs"],
                "Compound_Name": name,
                "Parent_SMILES": smi,
                "Dimorphite_States": "",
                "Dimorphite_Status": "PROTONATION_FAILED",
            })
            continue

        states = list(states)
        print(f"   Dimorphite-DL returned {len(states)} state(s):")
        for s in states:
            print(f"      {s}")

        rows.append({
            "Source_IMPHY_IDs": c["Source_IMPHY_IDs"],
            "Compound_Name": name,
            "Parent_SMILES": smi,
            "Dimorphite_States": " | ".join(states),
            "Dimorphite_Status": "OK" if states else "PROTONATION_FAILED",
        })

    with open(OUTPUT_PATH, "w", newline="", encoding="utf-8") as f:
        writer = csv.DictWriter(f, fieldnames=[
            "Source_IMPHY_IDs", "Compound_Name", "Parent_SMILES",
            "Dimorphite_States", "Dimorphite_Status",
        ])
        writer.writeheader()
        writer.writerows(rows)

    print("\n" + "=" * 70)
    print(f"DONE. Wrote {OUTPUT_PATH}")
    print("Next: switch to pymol-env and run stage3b_openbabel_crosscheck.py")
    print("=" * 70)


if __name__ == "__main__":
    main()
