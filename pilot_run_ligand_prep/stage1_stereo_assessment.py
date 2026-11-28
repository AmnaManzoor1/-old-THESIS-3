"""
Stage 1 -- Independent Stereochemistry Assessment
Ligand Preparation Pipeline | 13-compound pilot batch

WHAT THIS SCRIPT DOES (plain language):

For each of the 13 pilot compounds, we take its parent SMILES string (a short
text code that describes a molecule's 2D structure -- which atoms, which
bonds, what's connected to what) from Master_Library_Compiled.xlsx, and we
ask RDKit two questions about it:

  1. Does the SMILES parse into a valid molecule? (basic sanity check --
     correct valences, etc.)

  2. Where is the 3D shape of the molecule left ambiguous by the SMILES?
     A SMILES can specify a stereocenter's shape explicitly (e.g. it tells
     you a carbon's four attached groups point a specific way in 3D), or it
     can leave that same stereocenter unspecified. This script finds every
     such point in the molecule -- both "atom" stereocenters (like a
     tetrahedral carbon) and "bond" stereocenters (like a C=C double bond,
     which can be cis or trans) -- and records, for each one, whether the
     SMILES already pins it down or leaves it open.

We are NOT deciding anything about the open ones yet. We're just taking an
honest inventory. Per the frozen pipeline spec, resolving each open
stereo-element (via literature lookup, or falling through to enumeration in
Stage 2) is a human decision made one element at a time -- never something
a script guesses or defaults.

OUTPUTS (two sheets in one Excel file):

  1. "Compound_Summary" -- one row per compound: parse status, how many
     atom-type and bond-type stereo-elements are defined vs. undefined, and
     a comparison against what Master_Library_Compiled.xlsx already has on
     record in its Defined_stereocenters / Undefined_stereocenters columns
     (that file's numbers only count atom-type stereocenters by convention,
     per the Stage 3 finding in the Master Library rerun -- so we compare
     against that specifically, not against our bond-type count).

  2. "Stereo_Element_Queue" -- one row per UNRESOLVED stereo-element across
     all 13 compounds. This is the actual to-do list for the manual
     literature-lookup step that comes next. The resolution_source and
     literature_citation columns are left blank on purpose -- you and I
     fill those in by hand, compound by compound, once we see this list.

If a SMILES fails to parse, that compound gets flagged SMILES_PARSE_FAILED
in the summary sheet and is excluded from further stages until manually
reviewed -- it is never silently dropped.
"""

import openpyxl
from rdkit import Chem
from rdkit.Chem import FindPotentialStereo
from rdkit.Chem.EnumerateStereoisomers import StereoEnumerationOptions  # not used yet, just confirming import path exists for Stage 2 later

# ---------------------------------------------------------------------------
# STEP 0: Settings -- EDIT THIS PATH if your Master Library file lives
# somewhere else on your machine.
# ---------------------------------------------------------------------------
MASTER_LIBRARY_PATH = r"Master_Library_Compiled.xlsx"   # assumes same folder as this script
OUTPUT_PATH = r"Stage1_Pilot_Stereo_Assessment.xlsx"

# The 13 pilot compound names, exactly as they appear in the
# Compound_Name column of Master_Library_Compiled.xlsx.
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


def load_pilot_rows(path, names):
    """
    Reads Master_Library_Compiled.xlsx and pulls out just the rows for our
    13 pilot compounds, matched by exact name (case-insensitive, whitespace-
    trimmed) against the Compound_Name column.

    Returns a list of dicts, one per compound, with the columns we need.
    Prints a warning if any name doesn't match exactly one row -- this is
    a safety check, not something to silently paper over.
    """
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
                "Master_Defined_stereocenters": r[idx["Defined_stereocenters"]],
                "Master_Undefined_stereocenters": r[idx["Undefined_stereocenters"]],
            }

    missing = [n for n in names if n not in found]
    if missing:
        print("!!! WARNING -- these compounds were NOT found by exact name match:")
        for m in missing:
            print("   -", m)
        print("Stopping here so we can look into it together rather than proceeding with a partial list.")
        raise SystemExit(1)

    print(f"Matched all {len(found)} of {len(names)} pilot compounds by exact name. Good.")
    return [found[n] for n in names]  # preserve the original pilot list order


def assess_stereochemistry(smiles):
    """
    Runs RDKit's two checks on a single SMILES string.

    Returns a dict with:
      - parse_ok: True/False
      - mol: the RDKit molecule object (or None if parsing failed)
      - atom_elements: list of dicts, one per atom-type stereo-element found
      - bond_elements: list of dicts, one per bond-type stereo-element found

    Each element dict has: element_type, atom_or_bond_idx, specified (bool)
    "specified" means the SMILES already pinned this one down;
    "specified=False" means it's an open question for Stage 1.5/2.
    """
    mol = Chem.MolFromSmiles(smiles, sanitize=True)
    if mol is None:
        return {"parse_ok": False, "mol": None, "atom_elements": [], "bond_elements": []}

    # FindPotentialStereo looks at the molecule's graph (not 3D geometry,
    # since we don't have 3D coordinates yet -- that comes in Stage 5) and
    # finds every place stereochemistry COULD matter, whether or not the
    # SMILES actually specified it.
    stereo_info = Chem.FindPotentialStereo(mol, cleanIt=False, flagPossible=True)

    atom_elements = []
    bond_elements = []
    for si in stereo_info:
        # si.type is an RDKit StereoType enum member, e.g.
        #   StereoType.Atom_Tetrahedral, StereoType.Bond_Double, etc.
        # si.specified is a StereoSpecified enum member: Specified or Unspecified.
        # We compare against the enum members directly (not by fuzzy string
        # matching) so this can't silently misclassify things due to case
        # differences in the string representation.
        is_atom = si.type == Chem.StereoType.Atom_Tetrahedral
        is_specified = si.specified == Chem.StereoSpecified.Specified
        entry = {
            "element_type": "atom" if is_atom else "bond",
            "atom_or_bond_idx": si.centeredOn,
            "specified": is_specified,
        }
        if is_atom:
            atom_elements.append(entry)
        else:
            bond_elements.append(entry)

    return {
        "parse_ok": True,
        "mol": mol,
        "atom_elements": atom_elements,
        "bond_elements": bond_elements,
    }


def main():
    print("=" * 70)
    print("STAGE 1 -- Independent Stereochemistry Assessment (13-compound pilot)")
    print("=" * 70)

    pilot_rows = load_pilot_rows(MASTER_LIBRARY_PATH, PILOT_COMPOUNDS)

    summary_rows = []
    queue_rows = []

    for row in pilot_rows:
        imphy_id = row["Source_IMPHY_IDs"]
        name = row["Compound_Name"]
        smiles = row["SMILES"]

        print(f"\nProcessing: {name}  ({imphy_id})")
        print(f"   SMILES: {smiles}")

        result = assess_stereochemistry(smiles)

        if not result["parse_ok"]:
            print("   !!! SMILES_PARSE_FAILED -- flagged for Manual_Review_Queue")
            summary_rows.append({
                "Source_IMPHY_IDs": imphy_id,
                "Compound_Name": name,
                "SMILES": smiles,
                "parse_status": "SMILES_PARSE_FAILED",
                "n_defined_atoms": None,
                "n_undefined_atoms": None,
                "n_defined_bonds": None,
                "n_undefined_bonds": None,
                "Master_Defined_stereocenters": row["Master_Defined_stereocenters"],
                "Master_Undefined_stereocenters": row["Master_Undefined_stereocenters"],
                "discrepancy_vs_master_library": "N/A - parse failed",
            })
            continue

        atom_els = result["atom_elements"]
        bond_els = result["bond_elements"]

        n_defined_atoms = sum(1 for e in atom_els if e["specified"])
        n_undefined_atoms = sum(1 for e in atom_els if not e["specified"])
        n_defined_bonds = sum(1 for e in bond_els if e["specified"])
        n_undefined_bonds = sum(1 for e in bond_els if not e["specified"])

        # Cross-check against what Master_Library_Compiled.xlsx already has
        # on record. Per the Stage 3 finding in the Master Library rerun,
        # those columns count ATOM-type stereocenters only (not bond E/Z),
        # so we compare against our atom-only counts specifically.
        master_defined = row["Master_Defined_stereocenters"]
        master_undefined = row["Master_Undefined_stereocenters"]

        discrepancy = "none"
        if master_defined is not None and master_undefined is not None:
            if (n_defined_atoms != master_defined) or (n_undefined_atoms != master_undefined):
                discrepancy = (
                    f"MISMATCH: Stage1 computed defined={n_defined_atoms}, "
                    f"undefined={n_undefined_atoms} vs Master Library "
                    f"defined={master_defined}, undefined={master_undefined}"
                )

        print(f"   Atom stereocenters:  {n_defined_atoms} defined, {n_undefined_atoms} undefined")
        print(f"   Bond stereocenters:  {n_defined_bonds} defined, {n_undefined_bonds} undefined")
        print(f"   Cross-check vs Master Library: {discrepancy}")

        summary_rows.append({
            "Source_IMPHY_IDs": imphy_id,
            "Compound_Name": name,
            "SMILES": smiles,
            "parse_status": "PASS",
            "n_defined_atoms": n_defined_atoms,
            "n_undefined_atoms": n_undefined_atoms,
            "n_defined_bonds": n_defined_bonds,
            "n_undefined_bonds": n_undefined_bonds,
            "Master_Defined_stereocenters": master_defined,
            "Master_Undefined_stereocenters": master_undefined,
            "discrepancy_vs_master_library": discrepancy,
        })

        # Add every UNDEFINED element (atom or bond) to the manual-review queue.
        for e in atom_els + bond_els:
            if not e["specified"]:
                queue_rows.append({
                    "Source_IMPHY_IDs": imphy_id,
                    "Compound_Name": name,
                    "element_type": e["element_type"],
                    "atom_or_bond_idx": e["atom_or_bond_idx"],
                    "resolution_source": "",       # to be filled in manually: Literature / Enumerated
                    "literature_citation": "",     # to be filled in manually if resolution_source = Literature
                })

    # -----------------------------------------------------------------
    # Write output workbook with two sheets
    # -----------------------------------------------------------------
    out_wb = openpyxl.Workbook()

    ws1 = out_wb.active
    ws1.title = "Compound_Summary"
    summary_headers = [
        "Source_IMPHY_IDs", "Compound_Name", "SMILES", "parse_status",
        "n_defined_atoms", "n_undefined_atoms",
        "n_defined_bonds", "n_undefined_bonds",
        "Master_Defined_stereocenters", "Master_Undefined_stereocenters",
        "discrepancy_vs_master_library",
    ]
    ws1.append(summary_headers)
    for row in summary_rows:
        ws1.append([row[h] for h in summary_headers])

    ws2 = out_wb.create_sheet("Stereo_Element_Queue")
    queue_headers = [
        "Source_IMPHY_IDs", "Compound_Name", "element_type", "atom_or_bond_idx",
        "resolution_source", "literature_citation",
    ]
    ws2.append(queue_headers)
    for row in queue_rows:
        ws2.append([row[h] for h in queue_headers])

    out_wb.save(OUTPUT_PATH)

    print("\n" + "=" * 70)
    print(f"DONE. Wrote {OUTPUT_PATH}")
    print(f"  Compound_Summary: {len(summary_rows)} rows")
    print(f"  Stereo_Element_Queue: {len(queue_rows)} unresolved elements to review")
    print("=" * 70)


if __name__ == "__main__":
    main()
