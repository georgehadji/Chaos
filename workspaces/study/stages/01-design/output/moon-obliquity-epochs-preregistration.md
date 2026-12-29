# Preregistration: moon-obliquity-epochs

**DRAFT, not frozen. Nothing has run. The owner decides the open points at the end first.**

## Header

| Field | Value |
|-------|-------|
| Study slug | moon-obliquity-epochs |
| Paper | none; idea 27, follows study moon-obliquity (D154, D156) |
| Claims | those of LaskarJoutelRobutel1993 ("the letter"), not C1 to C3 |
| Value types | REPRODUCES (P1 to P4), FALSIFIES (P5), NEGATIVE allowed (`/_config/value-types.md`) |
| Decisions | D174 |
| Git SHA at freeze | not frozen |
| SHA-256 of this file | not frozen |
| Amendment log | none |

Question. The letter gives no epoch for its figures. Study moon-obliquity started at J2000 and found afterwards that some of its verdicts change with the epoch. Which statements of the letter hold for every epoch, and what makes the others change?

What is known before the freeze:
- At seven epochs within 150 kyr of J2000, with psi0 = 0: the rule of H1 passes 4 times, H4a 5 times, H4c never; H3, H4b and H6 pass every time.
- At 41 epochs of the last 400 kyr, spin 1.6: the misfit to Fig. 4b, with a fitted initial angle, is below 1 deg at 16, with a spacing of about 170 kyr between the worst epochs. P5 was formed from this.
- No epoch between 400 kyr and 14 Myr before J2000 was used as a start on the full grid. The orbits of the calibration of moon-obliquity started 36 Myr before J2000. The orbits of its other runs passed through the interval of this study.

## Hypotheses

"Passes at an epoch" means the decision rule of the parent study, unchanged, on the run with psi0 = 0. An epoch is the unit; there are 60.

| ID | Statement | Decision rule (PASS when) | Expected |
|----|-----------|---------------------------|----------|
| P1 | With the Moon the chaotic zone is about 60 to 90 deg, whatever the epoch | the rule of H1 (lower edge 55 to 65, upper edge 85 to 95) passes at 54 or more epochs | FAIL |
| P2 | Without the Moon at spin 1.22 the zone goes from near 0 to 80 or 85 deg, whatever the epoch | the rule of H3 (lower edge at most 5, upper edge 75 to 90) passes at 54 or more epochs | PASS |
| P3 | Without the Moon at spin 1.6 the zone ends at about 85 deg, whatever the epoch | the rule of H4a (upper edge 80 to 90) passes at 54 or more epochs | FAIL |
| P4 | The entry at small obliquity in Fig. 4 (spin 1.6) is common, not a rare choice of epoch and angle | at 15 or more epochs, at least one of the four psi0 gives a variation (max - min) above 25 deg at some eps0 of at most 6 deg | PASS |
| P5 | The epoch acts through the beat of the orbital lines s3 and s6 | the statistic R2 of "Metrics" is at least 0.5 and its permutation p value is below 0.01 | open |

P4 uses 25 deg and not the 30 deg of H4c, because in Fig. 4b itself only isolated points pass 30 (D154). H4c with 30 deg is reported next to it.

## Panel

Grid scan, stage 02 is skipped. System F8 on La2010a (Laskar2011), backward in time.

- Cases: `moon`; without the Moon at 1.0, 1.22 and 1.6 times the present spin rate.
- Epochs: 60. The interval from 0.4 to 14 Myr before J2000 is cut into 60 equal parts, with one uniform draw in each (`StableRNG(174)`), rounded to 1000 years. The list is written into this file at the freeze. Every window then ends within 50 Myr of J2000, the reliable span of the orbit (Laskar2011).
- Angles: psi0 = 0, 90, 180 and 270 deg, in the orbit plane of the epoch.
- Grid: eps0 = 0 to 170 deg by 0.1 (1701 starts).
- Run `epochs`: all of the above, step 1000 years, 36 Myr. Run `half-step`: step 500 years at every tenth epoch, psi0 = 0.
- Run `j2000`: the run `base` of moon-obliquity again. It must give the committed values, otherwise the study stops.

## Methods

F8 with S8 (PEFRL), step 1000 years; naff-fma (`window_frequency`, `weighted_phase_frequency`); all `verified`. Float64. No key of `numerics-defaults.toml` is overridden. The functions of `/verify/moon-obliquity-core.jl` are used unchanged.

## Metrics

- Records, chaotic start (limit 0.5 arcsec/yr) and zones: "Metrics" of `moon-obliquity-preregistration.md`, unchanged.
- Beat phase of the epoch t: theta = 2 pi t / T_b. T_b = 1296000/(26.348 - 18.848) = 172.8 kyr, from s6 and s3 of La2010a (Laskar2011 Table 6).
- R2: for spin 1.6, the lowest eps0 with a variation above 25 deg (for each of the four psi0) is regressed on 1, cos theta and sin theta over the 60 epochs. R2 is the mean of the four coefficients of determination. An epoch without such a start gets the value 45 deg, and their number is reported.
- p value: 10 000 random permutations of the epochs, the same permutation for the four psi0.

## Budget

1 632 960 orbits of 36 Myr, about 15 ms each with the frequency analysis (parent study): 7 CPU hours, about half an hour on 14 threads.

## Analysis plan

Tables: T1 decisions; T2 number of epochs that pass, per rule and psi0; T3 quantiles of every zone edge over the epochs; T4 `half-step` against `epochs`; T5 the regression of P5 for every edge.
Figures: F1 zone edges against the epoch, four cases; F2 the entry against the beat phase.

Robustness, reported and not used for the decisions: P1 to P3 with 48 and 57 epochs instead of 54, with each psi0, and with the tolerances 1 deg wider and narrower; P4 with 20 and 30 deg; P5 with T_b changed by 10 percent and with three free periods (100, 250 and 400 kyr) as a control that must score lower. The epoch is the variable of the study, so no further epoch run is needed (D156).

Everything else is exploratory and labelled so.

## Stopping rules

No early stop. A chunk is one run, case, epoch and psi0. A record that is not finite marks it as failed, and the analysis then stops without a decision. Changes after the freeze are amendments with a decision number, before the run.

## Open points for the owner

1. Level of "whatever the epoch": 54 of 60 (90 percent) as proposed, or another.
2. Orbit file: `La2010a_alkhqp3L.dat` (22 MB, SHA-256 checked by the library) is not kept in the project. A copy from the earlier study is still in the temporary folder of another session. Proposed: copy it to `data/`.
