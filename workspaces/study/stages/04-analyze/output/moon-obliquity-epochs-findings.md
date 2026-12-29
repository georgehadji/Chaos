# Findings: study moon-obliquity-epochs

Accepted by the owner on 2026-12-29 (D177). Source of every number: `moon-obliquity-epochs-tables.md`, T1 to T5 from the frozen plan, T6 to T8 exploratory and added after the run. Rules: `../../01-design/output/moon-obliquity-epochs-preregistration.md` (D175, amendment D176 before any epoch was computed). Run: commit `e8e30ac`, 98 minutes, 988 of 988 chunks without a failed record; run `j2000` gave the committed values of study moon-obliquity.

Rebuild: `python -X utf8 verify/moon-obliquity-epochs-analysis.py data/moon-obliquity-epochs workspaces/study/stages/03-run/output <out> data/la2010/La2010a_alkhqp3L.dat` and `julia --project=verify verify/moon-obliquity-epochs-figures.jl <out> <out>`.

## Confirmatory decisions

| ID | Verdict | Expected | Note |
|----|---------|----------|------|
| P1 zone with the Moon, 60 to 90 deg | FAIL | FAIL | 36 of 60 epochs, 54 needed. Fails with every psi0 (27 to 36), with 48 epochs instead of 54, and with 1 deg more tolerance (50) |
| P2 zone at 1.22, near 0 to 80 or 85 deg | PASS | PASS | 60 of 60; 57 to 60 over the psi0 |
| P3 zone at 1.6 ends at about 85 deg | PASS | FAIL | 60 of 60; 58 to 60 over the psi0 |
| P4 entry at small obliquity, 1.6 | PASS | PASS | 27 of 60, 15 needed. With 20 deg 28, with 30 deg only 3; the rule of H4c itself passes at 1 of 60 |
| P5 the epoch acts through the beat of s3 and s6 | FAIL | open | R2 0.053 (0.5 needed), p 0.17. With the beat changed by 1 kyr 0.052 and 0.053. The control periods give 0.036 or less |

P1 fails by little. The zone is there at every epoch and angle, with a lower edge of 51.7 to 59.3 deg and an upper edge of 84.4 to 91.6 deg (T3). At psi0 = 0 the lower edge is below the limit of 55 deg at 23 epochs, by 3.0 deg at most, and the upper edge is below 85 at one. The median lower edge, about 55 deg, lies on the limit, so the count measures the tolerance more than the zone.

## Deviations from the plan

None in the decisions. T6 to T8 were added to the analysis script after the run; T1 to T5 and the table of the zones are the same with and without them. A second program, written anew from the definitions, gave the same counts for P1 to P4 and the same R2 for P5.

## Exploratory: P5 asked the question in the wrong way

This section was written because P5 failed. It confirms nothing and does not change the verdict.

- **The beat is there once the initial angle is free.** P5 fits the entry for each fixed psi0 and averages the four fits. Taking the lowest entry of the four psi0 at each epoch gives R2 0.78 for the period of 172.8 kyr, and at most 0.04 for the five control periods (T7). With the period changed by 1 kyr it falls to 0.51 and 0.33. This agrees with the 170 kyr seen in study moon-obliquity, where the angle was fitted at each epoch.
- **What counts is the angle between the axis and the orbital lines.** The entry of the 240 runs follows the sum of psi0 and the phase of the lines s3 and s6 at the epoch, taken from the orbit file: R2 0.91, and 0.90 and 0.91 on epochs left out of the fit (T8). The line s6 alone gives 0.66. With the sign of psi0 changed the value is 0.02. For a fixed psi0 the two phases run with their own periods (69 and 49 kyr), and the beat, which is their difference, hardly shows.
- **The edges with the Moon follow the same angles in part:** R2 0.65 for the lower edge and 0.47 for the upper one, 0.36 to 0.64 on epochs left out (T8). So the epochs at which P1 fails are not random.
- **The other edges do not.** Without the Moon R2 is 0.11 or less for every edge, and the test on epochs left out gives no stable prediction (T8).
- **Rule and angle** (T6). At all four psi0 the rule of P1 passes at 2 of 60 epochs, that of P2 at 54 and that of P3 at 57. All failures of P2 and P3 are too low an upper edge.

The regression was formed after the failure of P5, with two signs and two widths of the filter tried (200 and 400 kyr, 0.91 and 0.89). The epochs left out come from the same run. A confirmation needs new epochs and a frozen rule.

## Numerical control

Half the step at six epochs changes no verdict of a rule and no entry (T4). One zone changes: 1.6 at -9432 kyr, lower edge 24.0 against 48.8 deg, where a gap in the zone is just closed or just open. No rule uses this edge; it is a reason not to read single lower edges at 1.6.
