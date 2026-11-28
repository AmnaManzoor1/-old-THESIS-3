# Ligand Preparation Pipeline — Frozen Specification
**PrtA Virtual Screening Thesis | Master Library: 456 compounds | Pilot batch: 13 compounds**

This document is the single source of truth for the ligand preparation pipeline. Parameters here must not be changed compound-by-compound during the full 456-run without a logged justification and an update to this file.

---

## Stage 1 — Independent Stereochemistry Assessment

| Field | Specification |
|---|---|
| **Input** | Parent SMILES from `Master_Library_Compiled.xlsx` (column `SMILES`) |
| **Software** | RDKit |
| **Version** | 2026.03.5 (must match receptor-prep environment) |
| **Parameters** | `Chem.MolFromSmiles(smi, sanitize=True)`; `Chem.FindPotentialStereo(mol, cleanIt=False, flagPossible=True)`. Manual sub-step: literature/database lookup per unresolved stereo-element, source recorded per assignment. |
| **Output** | Per-compound: `n_undefined_atoms`, `n_undefined_bonds`, `resolution_source` (None / Literature / Enumerated — assigned per element, not per molecule), `literature_citation` where applicable, `discrepancy_vs_master_library` (flags the 2 known Germacrone-epoxide / heptatrienone cases and any others) |
| **QC criterion** | SMILES parses and sanitizes without error; every unresolved element has a `resolution_source` before Stage 2 |
| **Failure condition** | `MolFromSmiles` returns `None`, or sanitization raises |
| **Flag generated** | `SMILES_PARSE_FAILED` |
| **Action on failure** | Exclude from further stages; log to `Manual_Review_Queue`; parent entry stays in Master_Library, never silently dropped |

## Stage 2 — Stereoisomer Enumeration (unresolved elements only)

| Field | Specification |
|---|---|
| **Input** | Parent mol + list of still-unresolved stereo-elements from Stage 1 |
| **Software** | RDKit `EnumerateStereoisomers` |
| **Version** | 2026.03.5 |
| **Parameters** | `StereoEnumerationOptions(tryEmbedding=False, unique=True, onlyUnassigned=True, maxIsomers=16)` -- **updated from the original `tryEmbedding=True` after pilot testing; see the geometric feasibility row below for why.** |
| **Geometric feasibility validation** | **DEVIATION FROM ORIGINAL SPEC, logged here per this document's own change-control rule.** Originally this stage relied on `tryEmbedding=True`'s internal, single-attempt 3D embedding check to filter out geometrically impossible candidate stereoisomers. Pilot testing found this internal check is NOT reliably reproducible across machines: the same input (3-Carene) gave different valid-isomer counts on different runs/platforms, even after passing an explicit random seed -- RDKit's underlying distance-geometry embedding search is not guaranteed bit-for-bit reproducible across platforms. **Replacement method:** candidates are generated with `tryEmbedding=False` (the full combinatorial set, unfiltered), then validated with a **majority-vote test**: each candidate undergoes 20 independent, differently-seeded embedding attempts (`AllChem.EmbedMolecule`, `randomSeed=0..19`, `useRandomCoords=True`, `maxAttempts=20` per trial) and is accepted only if ≥50% succeed. Confirmed stable across repeated runs and across Windows/Linux for all pilot compounds except one (next row). |
| **Manual chemistry-literature override (3-Carene only)** | Even the majority-vote test disagreed between test machines for 3-Carene specifically (Windows: 4/4 candidates passed; Linux: 2/4 passed) -- a platform-dependent edge case near a severe ring-strain boundary. Resolved directly from established organic chemistry rather than continuing to chase computational non-determinism: 3-Carene's skeleton is bicyclo[4.1.0]heptane (cyclopropane fused to a six-membered ring), and standard curriculum confirms only the *cis* ring-fusion is stable (citation: NC State Organic Chemistry / McMurry-style curriculum, Ch. 4.9, Problem 4-53: "cis-bicyclo[4.1.0]heptane is more stable than its trans isomer"). The two cis-fused enantiomers are hardcoded as the accepted result by canonical SMILES match for this one compound -- a fixed lookup, not a computation, so it cannot vary between platforms. Any future compound in the full 456-run showing similar cross-platform disagreement should be resolved the same way: investigated chemically, documented, and hardcoded. |
| **Output** | Stereoisomer SMILES per compound, tagged `S1`, `S2`, ... in the order they appear after filtering |
| **QC criterion** | Isomer count ≤ 16; count matches expectation from Stage 1 unresolved-element count (allowing for symmetry collapse and geometric-feasibility filtering) |
| **Failure condition** | 0 isomers generated for a compound flagged as needing enumeration, or count > 16 |
| **Flag generated** | `STEREO_ENUMERATION_FAILED` / `STEREO_CAP_EXCEEDED` / `PASS_MANUAL_OVERRIDE` (3-Carene case above) |
| **Action on failure** | Manual review; do not proceed with an arbitrary subset |

## Stage 3 — Protonation / Ionization State Prediction

| Field | Specification |
|---|---|
| **Input** | Parent 2D SMILES (constitution only, run once — not per stereoisomer) |
| **Software (primary)** | Dimorphite-DL |
| **Version** | 2.0.2 — **run in a dedicated conda environment** (`dimorphite-env`), isolated from the main pipeline because it hard-pins `rdkit<2026`, incompatible with the 2026.3.5 used everywhere else. Communicate via SMILES text files. |
| **Parameters** | `ph_min=6.4, ph_max=8.4, precision=1.0, max_variants=128` (tool defaults = physiological window) |
| **Software (cross-check)** | Open Babel 3.2.1, installed via conda-forge in `pymol-env`. Called via the command-line `obabel.exe` through Python's `subprocess`, **not** the `pybel` Python bindings — `pybel` showed intermittent Windows DLL loading failures during environment testing on this machine, while the CLI tool was consistently stable. |
| **Cross-check parameters** | `obabel -p 7.4`, invoked via `subprocess`. Every script that calls Open Babel must begin with `ctypes.windll.kernel32.SetErrorMode(0x0001 \| 0x0002)` to suppress Windows' blocking "Entry Point Not Found"-style popup dialogs and convert any DLL failure into a normal, catchable Python exception instead of an indefinite freeze — essential for an unattended 456-compound run. |
| **Output** | Protonated SMILES variants per compound, tagged `P1`, `P2`, ... |
| **QC criterion** | If Dimorphite returns 1 state: net formal charge must match Open Babel's single output → `PASS_CLEAN`. If Dimorphite returns >1 state: retain all as separate variants (no ranking — Dimorphite gives no population fraction to justify picking one); check whether Open Babel's answer matches any retained state. |
| **Failure condition** | Dimorphite/Open Babel disagree with no overlap, or Dimorphite throws an exception |
| **Flag generated** | `MULTIPLE_PROTONATION_STATES`, `PROTONATION_TOOL_DISAGREEMENT`, `PROTONATION_FAILED` |
| **Action on failure** | On disagreement: manual review. On Dimorphite-DL exception: **no automatic fallback of any kind** — flag `PROTONATION_FAILED` → `MANUAL_REVIEW` and stop there. The original input SMILES's charge state is not assumed to be chemically defensible by default; whether to use it, or something else, is a case-by-case human decision made during manual review, not an automatic pipeline step |

## Stage 4 — Ligand Variant Assembly & ID Assignment

| Field | Specification |
|---|---|
| **Input** | Stage 2 stereoisomers × Stage 3 protonation states (Cartesian product); each protonation pattern applied onto each stereoisomer's 2D mol |
| **Software** | RDKit + in-house Python |
| **Output** | `Ligand_Variant_ID` = `{IMPHY_ID}_S{n}_P{n}` (e.g. `IMPHY011660_S1_P2`), with full parent traceability columns retained |
| **QC criterion** | Variant count per compound = n_stereo × n_protonation, verified programmatically against Stage 2/3 outputs |
| **Failure condition** | Count mismatch |
| **Flag generated** | `VARIANT_COUNT_MISMATCH` |
| **Action on failure** | Halt for that compound; manual review — this is a bookkeeping integrity check and must never silently pass |

## Stage 5 — 3D Structure Generation

| Field | Specification |
|---|---|
| **Input** | Each Ligand_Variant 2D mol, explicit Hs added |
| **Software** | RDKit `AllChem.EmbedMultipleConfs` (ETKDGv3) |
| **Parameters** | `numConfs=20, randomSeed=42, pruneRmsThresh=0.5` (adds near-duplicate-conformer pruning so optimization isn't wasted on redundant conformers), `useRandomCoords=True` as embed fallback |
| **Optimization (primary)** | `AllChem.MMFFOptimizeMoleculeConfs(maxIters=2000)` |
| **Optimization (fallback)** | `AllChem.UFFOptimizeMoleculeConfs` if `MMFFGetMoleculeProperties` returns `None` (parameterization failure) |
| **Conformer selection rule** | Among converged conformers (`conv==0`), select global minimum energy. If none converged, select lowest-energy unconverged conformer and flag it explicitly — never silently treat it as equivalent to a converged result |
| **Output** | One selected 3D conformer per ligand variant + full log: conformers attempted, valid, energies (kcal/mol), optimization method used, converged Y/N |
| **QC criterion** | ≥1 valid conformer embedded; selected conformer's optimization converged; post-optimization molecular formula and ring count match pre-optimization; re-perceived stereochemistry (`AssignStereochemistryFrom3D`) matches the intended Stage 1–4 assignment |
| **Failure condition** | 0 valid conformers (`EMBEDDING_FAILED`); MMFF *and* UFF both fail (`OPTIMIZATION_FAILED`); post-optimization stereochemistry doesn't match intended assignment (`STEREO_MISMATCH_POST_3D` — checks that geometry optimization didn't invert a defined center) |
| **Flag generated** | `EMBEDDING_FAILED`, `MMFF_FAILED_UFF_USED`, `OPTIMIZATION_FAILED`, `STEREO_MISMATCH_POST_3D` |
| **Action on failure** | Manual review; variant excluded from pilot docking only after logging, never silently dropped |

## Stage 6 — PDBQT Conversion

| Field | Specification |
|---|---|
| **Input** | Selected 3D conformer (explicit Hs, correct formal charges from Stage 3) |
| **Software** | Meeko `MoleculePreparation` + `PDBQTWriterLegacy` |
| **Version** | 0.7.1 (pin exact) + `gemmi` dependency (not auto-installed with pip — install alongside) |
| **Parameters** | `charge_model='gasteiger'` (matches receptor prep), `rigid_macrocycles=False`, `min_ring_size=7`, `max_ring_size=33` (Meeko defaults — flexible macrocycle treatment kept deliberately for Salannin-class compounds, decision logged here) |
| **Consistency note** | Receptor preparation used ChimeraX Dock Prep (initial structure/protonation) + **ADFRsuite-1.0** (Zn-specific AutoDock workflow, including `zinc_pseudo.py` via `adfrpython` for the Zn pseudoatom, plus manual correction of Zn²⁺/7×Ca²⁺ charges after automatic assignment zeroed them). Ligand prep uses Meeko rather than ADFRsuite — different tools for receptor vs. ligand is acceptable since both are Gasteiger-charge, Vina-compatible PDBQT outputs; the charge *model* (Gasteiger) is what's kept consistent, not the specific software package. **Do not refer to this as "MGLTools" in the thesis** — MGLTools/AutoDockTools was not the tool used. |
| **Output** | `.pdbqt` file per ligand variant |
| **QC criterion** | `PDBQTWriterLegacy` returns `is_ok=True`; atom count in PDBQT matches expected heavy+polar-H count **among real atoms only** -- for any polycyclic ligand, Meeko adds a pair of "G" glue pseudo-atoms per ring closure to represent the molecule as an acyclic torsion tree, which are real, expected, correctly-zero-charge additions and must be counted separately, not mistaken for a structural error (found and fixed during pilot testing on Allo-Aromadendrene); **no unexpected zero Gasteiger charges on real atoms** (explicit check, given the receptor-prep zeroing bug precedent; glue pseudo-atoms are excluded from this check since 0.000 is their correct, by-design charge); torsion tree (`ROOT`/`BRANCH`/`ENDBRANCH`) balanced |
| **Failure condition** | `is_ok=False`; zero-charge anomaly; atom count mismatch |
| **Flag generated** | `PDBQT_FAILED`, `PDBQT_ZERO_CHARGE_DETECTED` |
| **Action on failure** | Manual review; a file failing these checks is never sent to docking |

## Stage 7 — Rollup Status

Every `Ligand_Variant_ID` receives independent flags from Stages 1–6 (never overwritten) plus one rollup field:
`PASS_CLEAN` · `PASS_WITH_FLAGS` · `MANUAL_REVIEW` · `FAILED`

## Stage 8 — Pilot Validation (13 compounds)

3-Carene, α-Fenchene, 6-Hydroxycyclohexa-2,4-dien-1-one, p-Mentha-1,5,8-triene, Allo-Aromadendrene, α-Fenchyl alcohol, D-Glucosamine, D-Glucuronic Acid, Tiglic acid, Nicotinic acid, Norvaline, D-arabinonic acid, Salannin.

Run stages 1–6 end-to-end, inspect every output manually, confirm QC logic behaves as specified above. **Only after this passes are these parameters frozen for the full 456-compound run.**

---

### Pre-flight environment checklist (before running scripts)
- [x] `dimorphite-env` conda environment created, isolated from main `pymol-env` RDKit — verified working
- [x] Open Babel installed via conda-forge in main environment — verified working (see note below)
- [x] `meeko==0.7.1` + `gemmi` + `scipy` installed in main environment — verified working
- [x] RDKit confirmed still at 2026.03.5 in main environment after all installs — verified

### Environment setup notes (for methods/appendix)
All four tools were installed on the same Windows machine (`pymol-env` conda environment, plus an isolated `dimorphite-env` for Dimorphite-DL only, due to its `rdkit<2026` version pin) and independently verified functional before any ligand processing began.

One issue encountered: an initial Open Babel installation produced an intermittent DLL loading error (`libintl_dgettext` entry point not found) affecting the `pybel` Python bindings. Reinstalling `openbabel` together with its `fontconfig`, `gettext`, and `libintl` dependencies resolved it; ten consecutive verification runs afterward showed no recurrence. As a precaution, the pilot and full-library scripts call Open Babel via its command-line interface (found to be the more stable of the two interfaces on this machine) with Windows error-dialog suppression enabled, so that any residual DLL issue on a given compound raises a catchable error rather than freezing the run.
