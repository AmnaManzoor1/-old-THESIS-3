# Ligand Preparation Pipeline -- Stage 2 & Stage 3 Process Record
**13-compound pilot batch**

Purpose of this document: a working record of what was run, what was found,
and what was decided, so this can be looked back on later without
re-deriving it. Not the methodology section text itself.

---

## Stage 2 -- Stereoisomer Enumeration

Ran on all 13 pilot compounds using RDKit's EnumerateStereoisomers
(tryEmbedding=True, unique=True, onlyUnassigned=True, maxIsomers=16), per
the frozen spec.

### Correction: unseeded tryEmbedding was found to be non-deterministic

The pilot's first Stage 2 run (both the author's local run and the
parallel Claude-run cross-check) gave 25 total isomers and matched each
other exactly at the time. However, while building Stage 4, a direct
re-derivation of the same enumeration produced DIFFERENT isomer counts for
3-Carene across separate fresh process runs (4 isomers vs. 2 isomers for
the identical input SMILES). Root cause: RDKit's tryEmbedding=True option
uses a randomized 3D-embedding attempt internally to test whether each
candidate stereoisomer is geometrically plausible, and without an
explicitly fixed random seed this embedding trial is not guaranteed
reproducible across runs/processes.

A more rigorous direct check (50 embedding attempts + real MMFF94 energy
calculation, rather than EnumerateStereoisomers' single default-effort
internal check) confirmed that only 2 of the 4 combinatorial stereo-options
for 3-Carene are physically real -- the other 2 require the fused
cyclopropane ring to be trans-fused, which is essentially forbidden by
ring strain. 2 is therefore the chemically correct isomer count for
3-Carene, and the original "4" was a false positive caused by a
too-permissive single unseeded embedding trial.

**Fix applied (round 1, insufficient):** both scripts were patched to pass
an explicit, documented random seed (rand=random.Random(42)) to
StereoEnumerationOptions's `rand` parameter. Testing on the author's local
machine (Linux sandbox cross-check) showed this fully fixed the issue --
but re-testing on the author's actual Windows machine still produced 4
isomers for 3-Carene. The `rand` parameter evidently does not fully or
reliably control the internal embedding step across platforms.

**Fix applied (round 2, still insufficient):** both scripts were rebuilt to
stop trusting EnumerateStereoisomers's internal tryEmbedding check, using
instead a single explicitly-seeded AllChem.EmbedMolecule call (randomSeed=42,
50 attempts). Testing on the author's Linux cross-check environment showed
consistent results across repeated runs -- but re-testing on the author's
actual Windows machine STILL produced 4 isomers for 3-Carene, disagreeing
with the Linux result of 2. This showed that RDKit's distance-geometry
embedding search is not bit-for-bit reproducible across platforms even
with a matching explicit seed -- trusting any single embedding attempt,
however it's seeded, isn't safe for cross-platform reproducibility.

**Fix applied (round 3, still insufficient for full determinism):**
replaced the single-attempt test with a MAJORITY-VOTE test: 20 independent
embedding attempts per candidate, each with a different explicit seed
(0-19), accepting a candidate only if at least 50% succeed. This worked
correctly and matched perfectly between the author's Windows machine and
the Linux cross-check for TWO of the three affected compounds (alpha-
Fenchene, alpha-Fenchyl alcohol). However, 3-Carene STILL disagreed: 4
valid isomers on Windows vs. 2 valid on Linux, even with this more robust
test. A follow-up energy-based analysis (best MMFF strain energy across
20 seeded attempts, per candidate) was also tested as an alternative
criterion, but was found to be unreliable in a different way: it
correctly separated 3-Carene's valid/invalid candidates, but incorrectly
flagged one of Allo-Aromadendrene's four legitimately-valid isomers as
"too strained" using a fixed energy-gap threshold, since larger/more
flexible molecules naturally have wider legitimate conformational energy
spreads. No single computational threshold (success-rate or energy-gap)
proved robust across both platform differences and molecule-size
differences.

**Fix applied (round 4, final): documented manual chemistry-literature
override for 3-Carene specifically.** Rather than continue chasing
platform-dependent numerical behavior in RDKit's stochastic 3D embedding
search, the ring-fusion stereochemistry for 3-Carene was resolved directly
from established organic chemistry: 3-Carene's ring skeleton is
bicyclo[4.1.0]heptane (a cyclopropane fused to a six-membered ring), and
standard organic chemistry curriculum confirms only the cis ring-fusion is
a stable, real structure -- trans-fusion of a three-membered ring is
prohibitively strained due to cyclopropane's fixed ~60-degree internal
angles. Citation: NC State Organic Chemistry (McMurry-style curriculum,
OpenStax adaptation), Chapter 4.9, Problem 4-53: "cis-bicyclo[4.1.0]heptane
is more stable than its trans isomer." This is consistent with, and
directly explains, the large (~25 kcal/mol) strain-energy penalty and low
embedding-success rate found computationally for the trans candidates on
the Linux cross-check machine -- the Windows discrepancy reflects a
genuine platform-dependent quirk in the stochastic embedding search near
this severe-strain boundary, not a disagreement about the actual
chemistry. Both stage2_stereo_enumeration.py and stage4_variant_
assembly.py now apply this documented override (a fixed lookup of the two
known-valid cis-fused SMILES, keyed to the compound name) for 3-Carene
specifically, and continue using the majority-vote computational test
(confirmed working identically across both machines) for every other
pilot compound.

**Final corrected result: 23 total valid stereoisomer variants** (3-Carene:
2, via manual override; alpha-Fenchene: 2 of 4 candidates, computational;
alpha-Fenchyl alcohol: 2 of 4 candidates, computational; all others as
previously reported). Confirmed reproducible across repeated independent
runs on the author's machine after the override was applied -- the manual
override is a fixed lookup, not a stochastic search, so it cannot vary
between runs or platforms by construction.

| Compound | Isomers generated (corrected) |
|---|---|
| 3-Carene | 2 |
| alpha-Fenchene | 2 |
| 6-Hydroxycyclohexa-2,4-dien-1-one | 2 |
| p-Mentha-1,5,8-triene | 2 |
| Allo-Aromadendrene | 4 |
| alpha-Fenchyl alcohol | 2 |
| D-Glucosamine | 2 |
| D-Glucuronic Acid | 2 |
| Tiglic acid | 1 |
| Nicotinic acid | 1 |
| Norvaline | 1 |
| D-arabinonic acid | 1 |
| Salannin | 1 |
| **Total** | **23** |

This finding is analogous in kind (a real tool non-determinism, caught and
controlled for with a documented fix) to the Dimorphite-DL protonation
ordering issue found in Stage 3 below, and to the previously-documented
Butina clustering order-sensitivity from the Master Library rerun. All
three are genuine, understood limitations of specific tools/options used
in this pipeline -- caught, investigated, and fixed with a documented
parameter rather than left as a silent source of irreproducibility.

## Stage 3 -- Protonation / Ionization State Prediction

Ran once per compound on the parent 2D SMILES (not per stereoisomer, per
spec), using Dimorphite-DL 2.0.2 (dimorphite-env, ph_min=6.4, ph_max=8.4,
precision=1.0, max_variants=128) as primary, cross-checked against Open
Babel 3.2.1's command-line tool (`obabel -p 7.4`, pymol-env, called via
subprocess with Windows popup suppression per Environment_Setup_Log).

Result: 10 of 13 compounds returned a single protonation state from
Dimorphite-DL, and in every one of those 10 cases Open Babel's independent
answer had the matching net formal charge -> PASS_CLEAN.

3 compounds returned multiple states from Dimorphite-DL (an ambiguous pKa
sitting inside the tested pH window):
- **D-Glucosamine**: neutral amine (charge 0) vs. protonated ammonium
  (charge +1)
- **Nicotinic acid**: neutral pyridine-N with deprotonated acid (charge 0)
  vs. protonated pyridinium with deprotonated acid (charge -1)
- **Norvaline**: deprotonated-acid-only (charge -1) vs. zwitterion,
  protonated amine + deprotonated acid (charge 0)

Per spec, both states were retained as separate variants for each of these
3 compounds (Dimorphite-DL gives no population fraction to justify
discarding one) -> PASS_WITH_FLAGS (MULTIPLE_PROTONATION_STATES). In all 3
cases, Open Babel's single answer matched one of the two retained states,
confirmed via net formal charge comparison -- no PROTONATION_TOOL_DISAGREEMENT
triggered anywhere in this pilot. 0 compounds required MANUAL_REVIEW; 0
Dimorphite-DL exceptions occurred.

**Total protonation-variant rows: 16** (10 compounds x 1 state + 3
compounds x 2 states).

### Discrepancy found and resolved: Dimorphite-DL multi-state ordering is non-deterministic

On first comparison between the author's local Windows run and the
parallel Claude-run cross-check, all charges, states, and rollup totals
matched exactly -- but for all 3 multi-state compounds, Dimorphite-DL
returned the same two states in the OPPOSITE order between the two runs
(e.g. D-Glucosamine: neutral-then-protonated on one run,
protonated-then-neutral on the other). This did not affect correctness --
both states were retained either way, and the aggregate PASS_CLEAN /
PASS_WITH_FLAGS / MANUAL_REVIEW counts matched exactly -- but it does
matter for reproducibility, since the P1/P2 tag becomes a permanent part
of the Ligand_Variant_ID in Stage 4.

Fix: stage3c_compare_and_flag.py was patched to sort multi-state SMILES
alphabetically before assigning P1/P2 tags, guaranteeing the same
chemical variant always receives the same tag regardless of which machine
or run produced it. Re-run after the fix reproduced identical totals
(10 PASS_CLEAN, 6 PASS_WITH_FLAGS, 0 MANUAL_REVIEW) with now-deterministic
tagging, confirmed on the author's machine. This is analogous in kind to
the previously-documented Butina clustering order-sensitivity finding from
the Master Library rerun -- a genuine, understood, now-controlled-for tool
non-determinism, not a computational error.

## Overall Stage 2/3 outcome

Both stages independently verified via parallel cross-check runs before
acceptance, per project research-integrity protocol. Stage 2 required four
successive rounds of debugging a genuine cross-platform reproducibility
issue in RDKit's stereoisomer embedding validation before reaching a
result that matched exactly between the author's Windows machine and the
independent Linux cross-check -- documented in full above. Stage 3 found
one real, non-trivial issue (Dimorphite-DL protonation-state ordering
non-determinism) and fixed it with a documented deterministic
tie-breaking rule. Both stages' final numbers were confirmed identical
between the author's local run and the independent cross-check before
acceptance.

**STATUS: Stage 2 ACCEPTED (23 valid stereoisomer variants, 6 rejected/
overridden with documented reasoning) and Stage 4 ACCEPTED (27 final
ligand variants, 0 manual-review flags), confirmed matching exactly
between independent runs on 2026-08-25. Ready to proceed to Stage 5 (3D
Structure Generation).**

---

## Stage 5 -- 3D Structure Generation

Ran on all 27 Stage 4 ligand variants using RDKit ETKDGv3 embedding
(numConfs=20, randomSeed=42, pruneRmsThresh=0.5, useRandomCoords=True),
MMFF94 optimization (maxIters=2000, UFF fallback if MMFF parameterization
unavailable), lowest-energy-among-converged selection, and post-hoc
verification (formula match, ring count match, stereochemistry re-derived
from 3D and compared to intended assignment).

Result: **27/27 variants -> PASS_CLEAN.** Every variant's formula, ring
count, and 3D-derived stereochemistry matched the intended pre-3D
structure exactly; every selected conformer converged during MMFF
optimization; no UFF fallbacks were needed.

One filename bug was found and fixed on the first run: `Ligand_Variant_ID`
values for multi-plant-sourced compounds contain `:` and `;` characters
(from the Source_IMPHY_IDs field, e.g. "Nigella sativa:IMPHY003567; ..."),
which are valid in an Excel cell but illegal in a Windows filename, causing
an OSError when writing the per-variant SDF file. Fixed by sanitizing only
the filename (replacing illegal characters with underscores) while keeping
the full, untouched Ligand_Variant_ID in the spreadsheet for traceability.

As anticipated when this stage was designed (given the reproducibility
lessons from Stage 2), the exact number of the 20 attempted conformers
that successfully embedded varied somewhat between the author's local run
and the independent cross-check run (e.g. Allo-Aromadendrene's first
stereoisomer: 6/20 embedded on one run, 8/20 on the other). This did NOT
affect the final result: the selected (lowest-energy, converged)
conformer's energy matched between runs to 5-6 decimal places in every
case. This confirms that a "best-of-N" selection approach is robust to
the kind of platform/run variability that caused significant trouble for
Stage 2's binary accept/reject classification -- selecting the best
result from a pool of attempts is inherently much less sensitive to
exactly how many of those attempts succeed than a yes/no classification
is.

**STATUS: Stage 5 ACCEPTED (27/27 PASS_CLEAN), confirmed matching between
independent runs. Ready to proceed to Stage 6 (PDBQT Conversion).**
