# Findings: study obliquity-indicators

Source of every number: `obliquity-indicators-tables.md`, T1 to T7 from the frozen plan, T8 to T15 exploratory and added after the run. Rules: `../../01-design/output/obliquity-indicators-preregistration.md`, frozen in commit `07d3d4c` before the run. Run: 40 of 40 chunks without a failed record.

Run: `julia -t 14 --project verify/obliquity-indicators.jl <La2010a file> workspaces/study/stages/03-run/output`, about 40 minutes; with a third argument `half-step-long` the exploratory control of T14, about 7 minutes, and with `cost` the measurement of T15, about 3 minutes. Rebuild: `python verify/obliquity-indicators-analysis.py workspaces/study/stages/03-run/output <out>` and `julia --project=verify verify/obliquity-indicators-figures.jl workspaces/study/stages/03-run/output/obliquity-indicators-base.tsv <out>/obliquity-indicators-tables.md <out> workspaces/study/stages/03-run/output/obliquity-indicators-psi90.tsv`.

## Confirmatory decisions

"Robust" has the meaning of the preregistration: every run gives the verdict of `base` (T5). H4 pools the runs, and H5 compares two runs, so the word does not apply to them.

| ID | Verdict | Note |
|----|---------|------|
| H1 same zones | FAIL, not robust | expected. Only case 1.0 is below the 95 percent (93.7); the others have 96.5, 99.8 and 99.8. Run `psi270` passes with 95.1 |
| H2a tangent-only starts confirmed | PASS, robust | 95 of 126 (75 percent) |
| H2b frequency-only starts confirmed | FAIL, robust | 72 of 194 (37 percent); 31 to 42 percent over the runs. The calibration gave 62 percent |
| H2c frequency-only starts without exponential growth | PASS, robust | 157 of 194 (81 percent) |
| H3 frequency needs at most half the time | PASS, robust | four of four cases in `base`. In case 1.0 the ratio is exactly 2, and in runs `epoch87` and `epoch130` it is 1 |
| H4 cause at low obliquity, case 1.0 | FAIL | 104 of 156 (67 percent; the rule asks for 80). `psi90` and `epoch87`: 104 of 105. The other five runs: 0 of 51 |
| H5 cause: slow change of the orbit | FAIL | with the Moon 97 to 11, which meets the rule; case 1.0 52 to 46, which does not. The rule asks for both |

Changing one limit (T6) never changes H1 or H3. H2b passes narrowly with the FLI limit 25 at 180 Myr (98 of 194) and 16 at 36 Myr (179 of 346), and clearly with the diffusion limit 0.5 at 36 Myr (28 of 43); H2c fails in the same three. H2a fails with the FLI limit 10 at 36 Myr (121 of 247).

## Deviations from the plan

None in the decisions. The run used 14 threads instead of 12; a repeat of 88 orbits with 9 threads gave the same printed digits. T8 to T15, F4, the run `half-step-long` and the measurement of the computing time were added after the run. Two hypotheses taken from the calibration, H4 and H5, do not hold on the new interval, and H2b passed there but fails here: the one calibration orbit was not typical (below).

## Exploratory

- **Where the methods agree.** In run `base` the main zones have the same edges within 0.7 deg with the Moon, at 1.22 and at 1.6 (T2). In case 1.0 the lower edge is 30.0 deg for the tangent and 37.8 for the frequency. The largest difference of an upper edge is in run `psi90` at 1.22, 83.8 against 90.2 deg.
- **With the Moon the frequency marks retrograde starts.** 82 of the 97 frequency-only starts have eps0 above 95 deg (T8). They form narrow zones near 106 to 112, 122 to 125 and 137 to 144 deg in every run on La2010a (T2). On the series with constant lines there is no such start and no such zone. FLI at 180 Myr marks 7 of the 97. This supports the slow change of the orbit as the cause; the series also has other phases and amplitudes, so the test is not pure.
- **Low obliquity, case 1.0.** The largest line is a line of the orbit only in the runs `psi90` and `epoch87`, and there only for starts whose obliquity comes below 1.5 deg within 36 Myr (T13). In these two runs nearly all starts up to 30 deg come so close to the pole. Coming close is not sufficient: in `psi180` 177 starts do, and none has such a line. A likely reason is that near the pole the free precession has a small amplitude in sin(eps) exp(i psi), so that the forced line is larger; the amplitudes were not stored, so this is an inference. The calibration orbit was of this kind.
- **The rest of case 1.0.** In the other five runs the disagreements lie in and at the edge of the chaotic zone (T8), where growth is slow (median Lyapunov time 1.5 Myr, T7). There 61 of the 112 in `base` are decided for the tangent, close to one half.
- **Speed depends on the goal** (T12). For balanced accuracy 0.95 the frequency method needs at most half the time in three cases in `base`, and in one or two cases in the other six runs. In several cases it never reaches 0.95 in 36 Myr. At 36 Myr FLI is the better one in all four cases of `base` (0.982, 0.951, 0.997, 0.983 against 0.971, 0.934, 0.984, 0.966; T4). An independent computation found the same order in all 28 pairs of long run and case. This holds for the limits of the plan. Without a limit (AUC, T4) the two methods are equal within 0.004 in `base`.
- **Computing time** (T15). For the same length of orbit the frequency method takes 1.2 to 1.35 times as long as FLI in this implementation, measured with the Moon. At the first times of `base` its gain in computing time is therefore a factor of about 1.6 where the length differs by two, and about 3 where it differs by four.
- **The advantage does not come from the neighbours only** (T12). With abs(p1 - p2) alone, one orbit per start as for the tangent, H3 would pass in six of seven runs and fail in `epoch130`.
- **Why the tangent method is slow** (T10). FLI of a regular start grows slowly with time and reaches 5 to 10 in this range, so a chaotic start stands out only when lambda T is above that. This rule gives the observed time in 17 of 28 cases; in the other 11 the observed time is the next one on the grid of times.
- **All disagreements of `base` together:** the majority of the long run gives the label of the tangent in 217 of 320 (T8).
- **The vote of FLI does not cause the difference between H2a and H2b** (T14). FLI has one of the three votes. With the widening alone the shares are 109 of 126 and 87 of 194, with the diffusion alone 80 of 126 and 97 of 194. The share is higher for the tangent-only starts with every vote and in every run. The verdict of H2b itself does depend on the rule: with the widening alone it passes in `psi90` and `epoch87`.
- **Slow growth is not excluded.** H2c says that FLI at 180 Myr stays below 40, a mean rate below 0.22 per Myr. With the limit 25 only 94 of 194 stay below (T6), while 4 percent of the regular starts of the reference exceed 25. So about half of the frequency-only starts grow more than a typical regular start.

## Numerical control

Halving the step changes no label of the tangent and at most 17 of 1701 labels of the frequency in a case; no edge of a zone moves. Thinning the orbit table changes at most 20 and 25 labels (T11), and moves an edge by up to 1.2 deg (case 1.0, tangent, 30.0 to 31.2; T2). Both are small against the changes from the initial angle and the epoch.

The controls of the plan end at 36 Myr, so the votes at 180 Myr had none. The run `half-step-long`, added later, closes this gap (T14). Single chaotic starts change: the majority differs for 9 to 43 of 1701 starts in a case. The counts hardly do: H2a 104 of 126 instead of 95, H2b 71 of 194 instead of 72, H2c 154 of 194 instead of 157, with the same verdicts.
