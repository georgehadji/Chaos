# Findings: study moon-obliquity

Source of every number: `moon-obliquity-tables.md` (T1 to T8) and `moon-obliquity-entry.md` (E1 to E4, exploratory, D154). Rules: `../../01-design/output/moon-obliquity-preregistration.md`, frozen in commit `fdac1fd` before the run. Run: 29 of 29 chunks without a failed record. A second run with 9 threads instead of 14 gave the same three SHA-256 values as those in the manifest (its files were not kept).

Rebuild: `python verify/moon-obliquity-analysis.py workspaces/study/stages/03-run/output <out>` and `julia --project=verify verify/moon-obliquity-figures.jl workspaces/study/stages/03-run/output <out>`. E1 to E4 and F6: `julia -t 14 --project=verify verify/moon-obliquity-entry.jl <La2010a file> <out>`, about 3 minutes; it reads `moon-obliquity-fig4b.tsv` and `moon-obliquity-zones.tsv` in `<out>`.

## Confirmatory decisions

| ID | Verdict | Note |
|----|---------|------|
| H1 zone with the Moon | PASS, not robust | 56.3 to 89.1 deg. In run `psi90` the lower edge is 54.4, outside the tolerance (55), so 5 of 6 runs agree. On the calibration interval it was 53.6. The lower edge lies about 4 to 6 deg below the "about 60" of the letter |
| H2 present Earth | PASS | known before the freeze |
| H3 zone at 1.22 | PASS, robust | 0.0 to 82.6 deg. The printed values 80 and 85 cannot be told apart: over the runs the upper edge lies between 78.7 and 84.6 |
| H4a zone at 1.6 | PASS, robust | upper edge 85.7; 81.7 to 86.6 over the runs |
| H4b start at 0 deg, 1.6 | PASS | variation 8.4 deg |
| H4c entry at 4 deg, 1.6 | FAIL | the variation first exceeds 30 deg at eps0 = 28.0 |
| H5 no Moon, present spin | PASS | known before the freeze |
| H6 above 50 deg in a few Myr, 1.22 | PASS | 294 of 404 starts within 5 Myr |
| H7 above 85 deg within 250 Myr | FAIL | 1.6: 9 of 360 starts (2.5 percent), which meets the minimum of 1 percent; 1.22: none, which does not. The rule asks for both |

## Deviations from the plan

None in the decisions. Tables T7 and T8 were added to the analysis script after the run; they are exploratory. The section on the epoch was added later, after the closing of the study (D154); "robust" in the table above has the meaning of the preregistration, the six runs, and those runs do not vary the epoch.

## Exploratory: the epoch of the start

All frozen runs start at J2000. The letter gives no epoch for Fig. 4. This section was written because H4c failed; the epochs and angles below were searched, so it explains the failure and confirms nothing.

- **Fig. 4 can be reproduced.** Minimum, mean and maximum of Fig. 4b were read from the scan. From J2000 the best initial angle leaves a misfit of 3.2 deg. From a start 40 kyr earlier it is 0.6 deg, with the same model, spin and orbit file (E1, F6). Features outside the fit agree as well: the jump at small obliquity is at 3.7 deg (letter 3.6), the precession rate at eps0 = 0 is 27.6 arcsec/yr (27.7), and the maximum first passes 50 deg at 26.1 deg (27.2) (E3).
- **The misfit is periodic in the epoch.** It is below 1 deg at 16 of 41 epochs in the last 400 kyr and is worst at 140 and 310 kyr before J2000 (E1). The spacing of about 170 kyr is near the beat of the lines -26.35 and -18.85 arcsec/yr of the orbit (Laskar2004a, Table 5), 173 kyr. That this beat is the mechanism is an inference and was not tested. J2000 lies near a bad phase. The match does not single out one epoch.
- **What does not explain Fig. 4 from J2000** (E2): a spin between 1.56 and 1.64 (misfit 2.8 or more), the direction of time or the La2004 series (2.9 or more), and Eq. (2) with the sign printed in the letter (7.0; the island disappears). The start at eps0 = 0 needs no initial angle: from J2000 it reaches 8.4 deg, in the figure about 11. The orbit La90 itself was not available, so a phase difference between La90 and La2010 is not excluded.
- **The level of H4c was fragile.** In Fig. 4b itself the variation just after the jump is 28 to 29 deg, and only isolated points pass 30. At seven epochs over 150 kyr with psi0 = 0, H4c as frozen fails every time (E4). H4c stays FAIL.
- **"Nearly 0" includes the island.** In Fig. 4b the curves are smooth from about 7 to 21 deg, and the wide chaotic zone starts near 27 deg. A main zone that starts well above 0, as here, agrees with the figure; its exact edge depends on the initial angle and on the epoch (T2, E4).
- **Two passing decisions depend on the epoch** (E4). H1 passes at 4 of 7 epochs: the edges lie at 53.4 to 58.0 and 84.2 to 91.0 deg, so the failures miss the tolerance by at most 1.6 deg. H4a passes at 5 of 7: at the other two the zone splits in the middle, and the largest part ends at 51.4 or 43.7 deg, although chaotic starts reach 87.6 and 84.2. H3, H4b and H6 pass at all seven. H2 and H5 concern the present Earth and were not varied; H7 was not repeated.

## Exploratory: other

- H4c depends on the level. The entry the letter describes is there, but at a larger obliquity and with a smaller variation. The variation first exceeds 25 deg at eps0 = 7.5 to 12.3, depending on psi0. From there up to 25 deg its median is 19 to 28 deg, and in three of four runs its largest value is 29.5 to 29.8 (T7). The maximum of the obliquity passes 30 deg at the same place. The letter says that the motion "can" enter the zone from 4 deg. In 249.9 Myr, 21 of 56 starts between 4 and 10 deg reach an obliquity above 30 deg, and 3 of 24 between 1 and 3 deg (T8); this is the largest obliquity, not the variation of the letter, and it does not repair H4c. The epoch of the start moves this entry to 3.7 deg (above).
- Lower edge of the zone at 1.6, not in the frozen rules: the letter prints "nearly 0" (Fig. 4). Here the main zone starts at 12.3 deg in `base` and at 17.7, 24.4 and 31.3 deg for the other three psi0, with a small zone near 8 to 12 deg (T2). From J2000 this is not reproduced; it has the same cause as H4c (above).
- H7 at 1.6: the starts that exceed 85 deg have eps0 of 23 deg or more. Of the 80 starts between 1 and 10 deg none exceeds 60 deg (T8).
- At 1.22 the bridge near 60 deg is crossed rarely: 44 of 360 starts exceed 60 deg, and the largest obliquity is 64.6 deg (T5).
- Without the Moon at the present spin the zone splits; no start up to 45 deg exceeds 55.4 deg in 249.9 Myr (T5).
- With the Moon the largest obliquity from eps0 up to 45 deg is 48.5 deg (T5): these starts stay outside the zone.

## Numerical control

The six runs hold four initial angles; `half-step` and `thin` repeat `base` with other numerics. Halving the step changes no edge. Thinning the orbit table to 2000 years moves an edge by at most 0.3 deg (T2, T4). The largest edge changes come from psi0, so they are a property of the system.
