# Findings: study moon-obliquity

Source of every number: `moon-obliquity-tables.md` (T1 to T8). Rules: `../../01-design/output/moon-obliquity-preregistration.md`, frozen in commit `fdac1fd` before the run. Run: 29 of 29 chunks without a failed record. A second run with 9 threads instead of 14 gave the same three SHA-256 values as those in the manifest (its files were not kept).

Rebuild: `python verify/moon-obliquity-analysis.py workspaces/study/stages/03-run/output <out>` and `julia --project=verify verify/moon-obliquity-figures.jl workspaces/study/stages/03-run/output <out>`.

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

None in the decisions. Tables T7 and T8 were added to the analysis script after the run; they are exploratory.

## Exploratory

- H4c depends on the level. The entry the letter describes is there, but at a larger obliquity and with a smaller variation. The variation first exceeds 25 deg at eps0 = 7.5 to 12.3, depending on psi0. From there up to 25 deg its median is 19 to 28 deg, and in three of four runs its largest value is 29.5 to 29.8 (T7). The maximum of the obliquity passes 30 deg at the same place. The letter says that the motion "can" enter the zone from 4 deg. In 249.9 Myr, 21 of 56 starts between 4 and 10 deg reach an obliquity above 30 deg, and 3 of 24 between 1 and 3 deg (T8); this is the largest obliquity, not the variation of the letter, and it does not repair H4c. A different orbit solution moves such an edge.
- Lower edge of the zone at 1.6, not in the frozen rules: the letter prints "nearly 0" (Fig. 4). Here the main zone starts at 12.3 deg in `base` and at 17.7, 24.4 and 31.3 deg for the other three psi0, with a small zone near 8 to 12 deg (T2). This is not reproduced. It is the same disagreement as H4c.
- H7 at 1.6: the starts that exceed 85 deg have eps0 of 23 deg or more. Of the 80 starts between 1 and 10 deg none exceeds 60 deg (T8).
- At 1.22 the bridge near 60 deg is crossed rarely: 44 of 360 starts exceed 60 deg, and the largest obliquity is 64.6 deg (T5).
- Without the Moon at the present spin the zone splits; no start up to 45 deg exceeds 55.4 deg in 249.9 Myr (T5).
- With the Moon the largest obliquity from eps0 up to 45 deg is 48.5 deg (T5): these starts stay outside the zone.

## Numerical control

The six runs hold four initial angles; `half-step` and `thin` repeat `base` with other numerics. Halving the step changes no edge. Thinning the orbit table to 2000 years moves an edge by at most 0.3 deg (T2, T4). The largest edge changes come from psi0, so they are a property of the system.
