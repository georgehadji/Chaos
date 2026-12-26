# Preregistration: obliquity-indicators

## Header

| Field | Value |
|-------|-------|
| Study slug | obliquity-indicators |
| Paper | none; idea 26, added to M7 (D157) |
| Research line | comparison of indicators on a driven physical system; not C1 to C3 |
| Value types | NOVEL (no such comparison found, literature topic `obliquity-indicators`), FALSIFIES, NEGATIVE allowed (`/_config/value-types.md`) |
| Decisions | D156 to D160 |
| Git SHA at freeze | parent of the commit that adds this file |
| SHA-256 of this file | recorded at run start in the run manifest, which refuses a file with uncommitted changes |
| Amendment log | none |

Checkpoint. The owner waived the approval questions (D159) and has not read this file before the freeze. A second agent (Sonnet) compared it with the scripts and computed the calibration results again with its own code: all equal. Its remarks on the text are taken up.

What was known before the freeze:

- The frequency method on 0 to 36 Myr before present, from study `moon-obliquity`: its zones, with a limit of 0.5 arcsec/yr. So one side of the comparison is known on the grid of run `base` and of the three runs with other precession angles.
- No tangent indicator was computed on 0 to 36 Myr before present, on any orbit (D157).
- The calibration below, on starts 36 Myr before present. All limits and all hypotheses come from it. The hypotheses say that the calibration repeats on the unseen interval; H1 is expected to fail.
- The long runs pass from the unseen interval into 36 to 180 Myr before present, which the calibration also covered, with other starts.

## Hypotheses

Decided on run `base`, unless the rule names other runs. "Chaotic" and "regular" are the labels of "Metrics".

| ID | Statement | Decision rule (PASS when) |
|----|-----------|---------------------------|
| H1 | Both methods mark the same zones at 36 Myr | in each of the four cases at least 95 percent of the grid lies inside the zones of both methods or outside the zones of both |
| H2a | A start that only the tangent marks as chaotic is chaotic in a longer run | the majority of the long run says chaotic for more than half of these starts, four cases pooled |
| H2b | A start that only the frequency marks as chaotic is chaotic in a longer run | the same for the frequency-only starts |
| H2c | The frequency-only starts change without exponential growth of the tangent | at least 75 percent of them have FLI at 180 Myr below its limit |
| H3 | The frequency method needs less time | its first time with balanced accuracy 0.90 is at most half of that of the tangent method, in at least three of four cases. The tangent method gets the better of FLI and MEGNO |
| H4 | Without the Moon at the present spin the frequency method marks regular starts at low obliquity, because its largest line is a line of the orbit and not of the axis | among the frequency-only starts with eps0 up to 30 deg in case 1.0, all long runs pooled, at least 80 percent have a largest line within 0.25 arcsec/yr of 17.758 or 18.845 (Laskar2004a, Table 5) in one of the two windows and FLI at 180 Myr below its limit. Undecided with fewer than 20 such starts |
| H5 | With the Moon, and without it at the present spin, most frequency-only starts come from the slow change of the orbit of the Earth | in run `series`, where the lines of the orbit are constant, their number is at most half of that in `base`, in each of the two cases |

H2a and H2b are undecided if there is no such start. H2b rests on the widening: in the calibration FLI and q at 180 Myr both say chaotic for only 30 of the 311 frequency-only starts, so its majority is mostly q and widening. T3 therefore also gives the number where both methods say chaotic. H2b and H2c can both pass. Then the axis does move to other obliquities, but because its forcing changes, not because nearby axes separate exponentially.

## Panel

Grid scan, stage 02 is skipped. System F8 (`/_config/catalogs/systems.md`) on La2010a (Laskar2011), backward in time.

- Cases: `moon`; without the Moon at 1.0, 1.22, 1.6 times the present spin rate.
- Grid: eps0 = 0 to 170 deg by 0.1 (1701 starts).
- Long runs, 180 Myr: `base` (start at J2000, psi0 = 0); `psi90`, `psi180`, `psi270`; `epoch43`, `epoch87`, `epoch130` (start 43, 87 and 130 kyr before J2000, psi0 = 0: a quarter, a half and three quarters of the 173 kyr beat found in `moon-obliquity`; D156). At J2000 the angles refer to the ecliptic and equinox; at other epochs the obliquity refers to the plane of the orbit at that time and psi0 to an axis of the frame of the orbit file, so psi0 = 0 is not the same direction as at J2000.
- Runs of 36 Myr: `half-step` (500 years); `thin` (orbit table thinned to 2000 years); `series` (the La2004 series, Laskar2004a, on a table with knots every 1000 years, used as a forcing with constant lines and not as the history of the Earth). It differs from La2010a also in its starting phases and amplitudes, not only in the constancy of its lines.

Beyond about 50 Myr (Laskar2011) La2010a is a possible orbit, not the history of the Earth. The indicators measure the chaos of the axis for a given orbit.

## Methods

F8 with its tangent dynamics (D158) and S8 (PEFRL), step 1000 years; I5 (FLI, largest over two deviations) and I8 (mean MEGNO, the larger of two deviations) from the start frame in the tangent plane; I12 (`window_frequency`, default window). All `verified`. Float64. No key of `numerics-defaults.toml` is overridden. SALI (I2) and lambda_1 are not used for decisions: the tangent plane has two dimensions and keeps area, so they follow from the same growth (D157).

Scripts: `/verify/obliquity-indicators.jl` and `-core.jl` (runs), `/verify/obliquity-indicators-analysis.py` (tables, decisions), `/verify/obliquity-indicators-figures.jl` (figures).

## Metrics

- Observation times T: 2.25, 4.5, 9, 18, 36 Myr; long runs also 180 Myr.
- FLI(T): ln of the largest growth of a deviation up to T. MEGNO(T): its mean value at T.
- Diffusion q(T): samples every 2000 years; p1, p2 are the frequencies of the largest line of sin(eps) exp(i psi) in the two halves of T, arcsec/yr; q is the larger of abs(p1 - p2) and of the second difference of p1 over the neighbours in the grid (as in `moon-obliquity`). The second difference uses three orbits per start, the tangent method uses one orbit with two deviations. Time here means the length of the orbit, not the computing time; the seconds of both parts are in the manifest.
- Label: chaotic when the value is above the limit.

| T (Myr) | 2.25 | 4.5 | 9 | 18 | 36 | 180 |
|---|---|---|---|---|---|---|
| FLI | 6.5 | 7.3 | 8.0 | 9.0 | 12.0 | 40 |
| MEGNO | 2.1 | 2.2 | 2.3 | 2.7 | 3.2 | |
| q (arcsec/yr) | 0.06 | 0.035 | 0.05 | 0.10 | 0.20 | 0.5 |

- Tangent-only: chaotic by FLI and regular by q, both at 36 Myr. Frequency-only: the reverse.
- Zones: the rule of `moon-obliquity` on the labels at 36 Myr.
- Votes of the long run: FLI(180) above 40; q(180) above 0.5; widening above 0.8 deg, where the widening is the range of the obliquity over 180 Myr minus the range over the first 36 Myr. The majority says chaotic with two or three votes. Each method has one vote of its own; the widening belongs to neither, but it measures motion in obliquity and so is closer to diffusion.
- Reference: the starts where FLI(180) and q(180) give the same label. Balanced accuracy of a method at T: the mean of its share of correct labels among the chaotic and among the regular starts of the reference.

Calibration (`obliquity-indicators-calibration-tables.md`). Starts 36 Myr before present, eps0 = 0.05 to 169.95 deg, psi0 = 0. Limits at 180 Myr: 40 lies in the thinly filled range between the two groups of FLI values in cases `moon`, 1.22 and 1.6; in case 1.0 the values are continuous there, so its labels depend more on the limit (T6); 0.5 is the limit of `moon-obliquity`. The other limits maximise the balanced accuracy over the four cases, rounded; 0.8 deg does the same for the widening. Result there: H1 fails (94.4, 85.6, 96.8, 99.9 percent); H2a 109 of 139; H2b 192 of 311; H2c 274 of 311; H3 passes in four cases; H4 100 of 111; H5 112 to 12 and 159 to 48. In the cases 1.22 and 1.6 the number does not fall there (17 to 18, 23 to 59), so H5 does not claim it for them.

## Budget

47 628 orbits of 180 Myr and 20 412 of 36 Myr. From the calibration: about 50 minutes with 12 threads.

## Analysis plan

Tables: T1 decisions; T2 zones of every run; T3 labels at 36 Myr and votes; T4 balanced accuracy and AUC (threshold-free) against the reference; T5 the decisions on every run; T6 sensitivity to seven changes of a limit; T7 growth rate at 180 Myr.
Figures: F1 both methods against eps0 at 36 Myr; F2 balanced accuracy against T; F3 the largest line and FLI at low obliquity, case 1.0.

Robustness, reported and not used for the decisions: H1 on all ten runs, H2 and H3 on the seven long runs. A verdict is called robust when all of them agree; the analysis script prints the count below T5.

The starts of a grid are neighbours on one curve and not independent, so counts are given without error bars or p-values.

Everything else is exploratory and labelled so.

## Stopping rules

No early stop. A chunk is one run and case. A record that is not finite marks it as failed in the manifest, and the analysis then stops without any decision. A tangent that is not finite stops the whole run with an error and no manifest is written. The runs are deterministic, so a repeat would not help: the cause is found and the repair is an amendment. Changes after the freeze are amendments with a decision number, before the run.
