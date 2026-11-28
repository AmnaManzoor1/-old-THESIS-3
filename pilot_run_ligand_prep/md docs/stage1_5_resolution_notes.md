# Stage 1.5 -- Manual Stereo-Element Resolution Decisions
Pilot batch (13 compounds) | Decided [date to fill in when finalized]

Per frozen spec: every unresolved stereo-element needs a resolution_source
(Literature or Enumerated) before Stage 2 enumeration runs.

## Decisions

| Compound | Element(s) | Decision | Source / Rationale |
|---|---|---|---|
| 3-Carene | 2 atom stereocenters (ring fusion) | **Enumerate** | Initially considered Literature based on Savage TJ, Croteau R (1993). Biosynthesis of monoterpenes: regio- and stereochemistry of (+)-3-carene biosynthesis. Arch Biochem Biophys 305(2):581-587. doi:10.1006/abbi.1993.1464 -- which shows (+)-3-carene synthase activity is stereospecific in conifer systems (Douglas fir, lodgepole pine). REVERSED to Enumerate after finding 3-Carene is documented (Wikipedia/PubChem, cross-checked against NIST WebBook CAS 13466-78-9 entry) to occur naturally as BOTH the racemate and enantio-enriched forms depending on source organism -- i.e. it is not universally the (+)-form in nature. No Curcuma longa-specific stereochemistry data was found. Given this, forcing a single (+)-configuration would not be defensible; enumeration is the safer, evidence-consistent choice. The Savage & Croteau citation is retained here as useful background (it explains why some plant sources ARE enantiopure) but is not used to fix the stereochemistry for this compound. |
| alpha-Fenchene | 2 atom stereocenters (ring fusion) | **Enumerate** | No single documented natural configuration found in literature search; registry/safety sources only, no stereochemistry consensus. |
| 6-Hydroxycyclohexa-2,4-dien-1-one | 1 atom stereocenter | **Enumerate** | Only 2 possible isomers; not worth a literature claim for this trivial case. |
| p-Mentha-1,5,8-triene | 1 atom stereocenter | **Enumerate** | Per user decision -- default to enumerate rather than continue searching. |
| Allo-Aromadendrene | 2 of 5 atom stereocenters (3 already defined in source SMILES) | **Enumerate** | Literature reports mixed/inconsistent natural configurations, and sourced from unrelated organisms (soft coral, various essential oils), not Curcuma longa or Azadirachta indica specifically. No clean consensus found. |
| alpha-Fenchyl alcohol | 2 of 3 atom stereocenters | **Enumerate** | Per user decision -- default to enumerate rather than continue searching. |
| D-Glucosamine | 1 atom stereocenter (anomeric C1) | **Enumerate** | Sugars undergo mutarotation -- both alpha and beta anomers genuinely coexist in solution equilibrium. This is a general sugar-chemistry principle (not a per-compound literature claim), consistent with the spec's "known racemates enumerated, not arbitrarily resolved" rule. |
| D-Glucuronic Acid | 1 atom stereocenter (anomeric C1) | **Enumerate** | Same mutarotation logic as D-Glucosamine. |

## Summary
- 0 compounds resolved via Literature
- 8 compounds resolved via Enumerate: all 12 elements
- Total: 12 elements, all now have a resolution_source assigned (Enumerate)

All 12 unresolved stereo-elements across the 13-compound pilot batch will be
handled by RDKit's EnumerateStereoisomers (Stage 2), capped at maxIsomers=16
per compound per the frozen spec. No compound in this pilot batch had
sufficiently strong, source-specific literature evidence to justify fixing
a single stereochemistry outright.
