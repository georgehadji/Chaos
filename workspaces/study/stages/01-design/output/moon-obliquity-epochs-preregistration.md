# Preregistration: moon-obliquity-epochs

## Header

| Field | Value |
|-------|-------|
| Study slug | moon-obliquity-epochs |
| Paper | none; idea 27, follows study moon-obliquity (D154, D156) |
| Claims | those of LaskarJoutelRobutel1993 ("the letter"), not C1 to C3 |
| Value types | REPRODUCES (P1 to P4), FALSIFIES (P5), NEGATIVE allowed (`/_config/value-types.md`) |
| Decisions | D174, D175, D176 |
| Git SHA at freeze | parent of the commit that adds this line |
| SHA-256 of this file | recorded at run start in the run manifest; the run refuses a file with uncommitted changes |
| Amendment log | D176, 2026-12-29, before any epoch was computed: run `j2000` stopped the study, because a change of the library (D168) had altered the rounding of the flow. The library is repaired; design, rules and scripts are unchanged |

Checkpoint. The owner approved the design on 2026-12-29 (D175), with the level of 54 of 60 epochs and the orbit file in `data/`. A second reader (subagent) then compared the design with the scripts; it found no fault that changes a decision, and its nine remarks on wording, tables and robustness are worked in.

Question. The letter gives no epoch for its figures. Study moon-obliquity started at J2000 and found afterwards that some of its verdicts change with the epoch. Which statements of the letter hold for every epoch, and what makes the others change?

What is known before the freeze:
- At seven epochs within 150 kyr of J2000, with psi0 = 0: the rule of H1 passes 4 times, H4a 5 times, H4c never; H3, H4b and H6 pass every time.
- At 41 epochs of the last 400 kyr, spin 1.6: the misfit to Fig. 4b, with a fitted initial angle, is below 1 deg at 16, with a spacing of about 170 kyr between the worst epochs. P5 was formed from this.
- No epoch between 400 kyr and 14 Myr before J2000 was used as a start on the full grid. The orbits of the calibration of moon-obliquity started 36 Myr before J2000. The orbits of its other runs passed through the interval of this study.

## Hypotheses

"Passes at an epoch" means the decision rule of the parent study, unchanged, on the run with psi0 = 0. An epoch is the unit; there are 60. A run without a main zone does not pass.

| ID | Statement | Decision rule (PASS when) | Expected |
|----|-----------|---------------------------|----------|
| P1 | With the Moon the chaotic zone is about 60 to 90 deg, whatever the epoch | the rule of H1 (lower edge 55 to 65, upper edge 85 to 95) passes at 54 or more epochs | FAIL |
| P2 | Without the Moon at spin 1.22 the zone goes from near 0 to 80 or 85 deg, whatever the epoch | the rule of H3 (lower edge at most 5, upper edge 75 to 90) passes at 54 or more epochs | PASS |
| P3 | Without the Moon at spin 1.6 the zone ends at about 85 deg, whatever the epoch | the rule of H4a (upper edge 80 to 90) passes at 54 or more epochs | FAIL |
| P4 | The entry at small obliquity in Fig. 4 (spin 1.6) is common, not a rare choice of epoch and angle | at 15 or more epochs, at least one of the four psi0 gives a variation (max - min) above 25 deg at some eps0 of at most 6 deg | PASS |
| P5 | The epoch acts through the beat of the orbital lines s3 and s6 | the statistic R2 of "Metrics" is at least 0.5 and its permutation p value is below 0.01 | open |

P4 uses 25 deg and not the 30 deg of H4c, because in Fig. 4b itself only isolated points pass 30 (D154). The count with 30 deg, and the rule of H4c itself (30 deg, psi0 = 0, eps0 from 2 to 6), are reported next to it.

## Panel

Grid scan, stage 02 is skipped. System F8 on La2010a (Laskar2011), backward in time.

- Cases: `moon`; without the Moon at 1.0, 1.22 and 1.6 times the present spin rate.
- Epochs: 60. The interval from 0.4 to 14 Myr before J2000 is cut into 60 equal parts, with one uniform draw in each (`StableRNG(174)`), rounded to 1000 years. Every window then ends within 50 Myr of J2000, the reliable span of the orbit (Laskar2011). In kyr from J2000: -418, -853, -861, -1292, -1452, -1653, -1962, -2188, -2268, -2564, -2845, -3085, -3311, -3545, -3677, -3969, -4140, -4257, -4671, -4924, -5056, -5224, -5496, -5714, -5991, -6267, -6365, -6536, -6940, -7161, -7227, -7634, -7707, -8083, -8163, -8533, -8767, -8883, -9138, -9432, -9640, -9818, -10102, -10183, -10501, -10687, -10927, -11177, -11404, -11673, -11863, -12176, -12233, -12465, -12778, -12907, -13196, -13492, -13593, -13989.
- Angles: psi0 = 0, 90, 180 and 270 deg, in the orbit plane of the epoch, measured from the x axis of the frame of the orbit file, carried into that plane (`spin_start`). The run `j2000` starts like the parent study, with psi from the equinox of J2000, so psi0 = 0 is not the same direction there.
- Grid: eps0 = 0 to 170 deg by 0.1 (1701 starts).
- Run `epochs`: all of the above, step 1000 years, 36 Myr. Run `half-step`: step 500 years at every tenth epoch, psi0 = 0.
- Run `j2000`: the run `base` of moon-obliquity again. It must give the committed values, otherwise the study stops.

## Methods

F8 with S8 (PEFRL), step 1000 years; naff-fma (`window_frequency`, `weighted_phase_frequency`); all `verified`. Float64. No key of `numerics-defaults.toml` is overridden. The functions of `/verify/moon-obliquity-core.jl` are used unchanged. Scripts: `/verify/moon-obliquity-epochs.jl` (runs), `/verify/moon-obliquity-epochs-analysis.py` (tables, decisions). The analysis was tested on artificial tables with planted answers only; the run script was tested on 680 starts 36 Myr before J2000, outside the epochs of the study, for format and speed.

## Metrics

- Records, chaotic start (limit 0.5 arcsec/yr) and zones: "Metrics" of `moon-obliquity-preregistration.md`, unchanged.
- Beat phase of the epoch t: theta = 2 pi t / T_b. T_b = 1296000/(26.348 - 18.848) = 172.8 kyr, from s6 and s3 of La2010a (Laskar2011 Table 6).
- R2: for spin 1.6, the lowest eps0 with a variation above 25 deg (for each of the four psi0) is regressed on 1, cos theta and sin theta over the 60 epochs. R2 is the mean of the four coefficients of determination. A run (epoch and psi0) without such a start gets the value 45 deg; an entry above 45 deg keeps its value; both numbers are reported. A column that is the same at all epochs counts as 0.
- p value: 10 000 random permutations of the epochs, the same permutation for the four psi0.

## Budget

1 632 960 orbits of 36 Myr in run `epochs`, 6804 in `j2000` and 40 824 in `half-step`. A chunk of 1701 orbits took about 5 s on 14 threads in the parent study: about 80 minutes. The run tables, about 180 MB, lie in `data/moon-obliquity-epochs/` (git-ignored) with their SHA-256 in the manifest; the zones of every run are committed.

## Analysis plan

Tables: T1 decisions; T2 number of epochs that pass, per rule and psi0; T3 quantiles of every zone edge over the epochs; T4 `half-step` against `epochs`, with the verdict of the rule at both steps; T5 the regression of P5, and the same regression for every zone edge.
Figures: F1 zone edges against the epoch, four cases; F2 the entry against the beat phase.

Robustness, reported and not used for the decisions: P1 to P3 with 48 and 57 epochs instead of 54, with each psi0, and with the tolerances 1 deg wider and narrower; P4 with 20 and 30 deg; P5 with T_b changed by 1 kyr, which shifts the phase by nearly half a cycle over the 13.6 Myr; on artificial data with a perfect beat this takes R2 from 1 to 0.5 to 0.7. Control for P5: periods 10 percent shorter and longer, 100, 250 and 400 kyr. The epochs span 79 beats, so a real beat gives a low R2 at all of them; if one scores as high as T_b, the report says that P5 does not single out this beat. If the rule of a case gives another verdict with half the step at more than one of the six epochs, the report calls the count of that rule uncertain. The epoch is the variable of the study, so no further epoch run is needed (D156).

Everything else is exploratory and labelled so.

## Stopping rules

No early stop. A chunk is one run, case, epoch and psi0. A record that is not finite marks it as failed, and the analysis then stops without a decision. Changes after the freeze are amendments with a decision number, before the run.
