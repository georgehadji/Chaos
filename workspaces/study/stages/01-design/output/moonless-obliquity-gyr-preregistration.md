# Preregistration: moonless-obliquity-gyr

**DRAFT, not frozen. No orbit of the panel has been read. The module amendment D178 is a draft, the literature list waits for the owner, and the owner freezes the design separately.**

## Header

| Field | Value |
|-------|-------|
| Study slug | moonless-obliquity-gyr |
| Paper | none; idea 28, follows study moon-obliquity |
| Claims | the long-term statement of LaskarJoutelRobutel1993 ("the letter", p. 617); not C1 to C3 |
| Value types | REPRODUCES (Q2, Q3), FALSIFIES (Q1), NEGATIVE allowed (`/_config/value-types.md`) |
| Decisions | D174, D178 |
| Git SHA at freeze | not frozen |
| SHA-256 of this file | not frozen |
| Amendment log | none |

Question. How often does the obliquity of an Earth without the Moon pass 60 and 85 deg within 4.5 Gyr, when the orbit of the Earth is one of many possible orbits instead of a single one?

The orbit of the Earth is predictable for about 50 Myr (Laskar2011). Beyond that, one orbit says nothing about how often an event occurs. H7 of moon-obliquity failed in the form "within 250 Myr" on one orbit; the letter names no time.

What is known before the freeze:
- moon-obliquity, one orbit, 249.9 Myr: at spin 1.22 no start passes 64.6 deg; at 1.6 the passage above 85 deg occurs, always from 23 deg or more.
- LiBatygin2014a: two chaotic parts joined by a bridge from 45 to 65 deg that is crossed in about 2 Gyr (order of magnitude, strictly periodic forcing, precession constant 1e-4 per year). The present study at spin 1.22 has 1.0e-4 per year (15.6/cos 23.4 deg times 1.22 arcsec/yr).
- LissauerBarnesChambers2012 (text read): a range of typically 20 to 25 deg over hundreds of Myr, and never more than 65 percent of the range of the frequency map (0 to 85 deg). Three orbital solutions; one run covers 4 Gyr, from -2 to +2 Gyr, most others less than 2 Gyr. It expects a wider range only after times that may exceed the life of a star like the Sun.
- A search of 2026-12-29 (topic `moonless-ensembles`) found no probability and no crossing time over an ensemble of orbits.
- Design checks on solution p50, which is not in the panel: the first 33 Myr of its orbit, and starts of 1 to 45 deg over its first 20 Myr (section "Design checks"). No other solution was opened.

## The ensemble of orbits

| Source | Content | Use |
|--------|---------|-----|
| Brown and Rein 2020, doi:10.5281/zenodo.4299102 (paper arXiv:2012.05177) | 96 integrations of the Sun and eight planets, 5 Gyr into the future, relativity as a potential, full states every 10 kyr; the runs differ by a shift of Mercury by multiples of 0.38 mm; 1.26 GB each, CC BY 4.0. The Earth is one body with the mass of the Earth and the Moon; the Moon itself is not in the model | the forcing of this study |
| Zeebe and Lantink 2024, ZB23-N64 | 64 solutions over the past 3.5 Gyr: eccentricity, inclination, obliquity and climatic precession every 400 years | not usable: the node of the orbit is not in the files, and the model needs it |
| Own integrations with REBOUND | about 37 hours per Gyr and core at a step of 5 days (measured on this computer while other jobs ran) | only for gate G2 |

The published orbits run into the future and the letter speaks of the past. The study therefore makes statements about the chaotic system, not about the history of the Earth.

Sampling. Samples every 10 kyr are coarser than the 1 kyr of La2010. A check on the La2004 series (`/verify/moonless-obliquity-gyr-sampling.jl`) interpolates such samples to 1 kyr with a windowed sinc: the largest error of k, h, q and p is 1.3e-7 with the window of amendment D178, against 6e-5 for a cubic spline. Over 13 Myr half of the starts change by less than 0.001 deg; chaotic starts separate, as they do after any small change. The series has no short-period terms and the published states have them, so gate G2 repeats the check on the real files.

Reading the files. They have the format of REBOUND 3.10.1, which REBOUND 5 no longer opens. Every snapshot has the same length, so the study script reads it directly. The stored planet states lack the last half drift of the integrator. That drift moves a planet along its orbit and does not change k, h, q and p, which are computed from the stored Jacobi coordinates with the parameter mu of the integrator. One year of the files is 365.2568983 days, not 365.25. The time stored in the files is a sum of rounded steps: on p50 it is off by up to 1 year within 33 Myr, and the error can grow to 1e-5 of the time, tens of thousands of years at 5 Gyr. The planets do not feel it, because the integrator uses the step itself. The study therefore counts steps: 453 036 between two snapshots, 10 000.17 years.

### Design checks on p50

| Check | Result |
|-------|--------|
| own integration (REBOUND 5.2.2, settings of `run.py`) at the exact step of the first 2000 samples, 20 Myr | k, h: 1.1e-7; q, p: 4e-9 |
| the same initial state integrated 1.3 Myr into the past, against La2010a | orbit normal 1e-5 rad over 0.1 Myr and 9e-4 rad over 1 Myr; minimum and maximum of the obliquity without the Moon, four starts, within 0.03 deg. Over 3 Myr: 3e-3 rad and 0.22 deg |
| line s6 over 33 Myr | -26.3478 arcsec/yr |
| line s3 over 33 Myr | -18.840 arcsec/yr |
| the first 1 Myr against the La2004 series | the maximum differs by 1.1 deg. The series has 24 terms and is already 2e-3 rad off at t = 0, so it is no reference for this purpose |
| interpolation against an own integration sampled every 1 kyr, 19.7 Myr, 8 spin rates, 360 starts each | k, h: 1.0e-4 at most; q, p: 6e-6. Median difference of the obliquity over 3 Myr at most 0.0009 deg. Over 19.7 Myr 1.9 deg at spin 1.22 and at most 0.015 deg at the others; a control with the start moved by 3e-4 deg gives 1.5 and at most 0.009 deg. Distance of the distributions of the largest obliquity at most 0.064, control 0.053 |
| cost | 0.9 s per orbit of 4.5 Gyr |

## Hypotheses

| ID | Statement | Decision rule (PASS when) | Expected |
|----|-----------|---------------------------|----------|
| Q1 | In the long term the obliquity exceeds 85 deg for many primordial spin rates (letter, p. 617) | at 4 or more of the 8 spin rates, the lower 95 percent bound of S85(4.5 Gyr) is above 0.01 | open |
| Q2 | The bridge from 45 to 65 deg is crossed in about 2 Gyr (LiBatygin2014a) | at spin 1.22, the median of the first time above 65 deg lies in 0.7 to 6 Gyr, a factor of 3. Undecided when fewer than half of the starts cross within 4.5 Gyr | open |
| Q3 | An orbit covers at most 65 percent of the range of the frequency map in 4 Gyr (LissauerBarnesChambers2012) | at spin 1.0, 99 percent or more of the orbits have max - min of at most 55.25 deg over 4 Gyr (0.65 times 85 deg). The source has one run of that length, so the same share after 1 and 2 Gyr is reported beside it | open |
| Q4 | One orbital solution is not enough for a frequency statement | for S60(1 Gyr) at the spin rate where the mean is nearest to 0.5, the lower 95 percent bound of the share of variance between solutions is above 0.05 | PASS |

A FAIL of Q1 rejects "within 4.5 Gyr at these spin rates", not the letter, which names neither.

## Panel

Grid, stage 02 is skipped.

- Solutions: 32 of the 96, the first of `shuffle(StableRNG(174), ids)` with the ids in ascending order, drawn on 2026-12-29 before any file was fetched (owner: "Yes" to the proposal with 32): m1150, m1115, m915, m850, m785, m715, m615, m585, m515, m450, m385, m285, m215, m25, m15, p15, p115, p250, p285, p315, p350, p415, p485, p585, p675, p685, p850, p985, p1015, p1075, p1085, p1150. Script: `/verify/moonless-obliquity-gyr-download.py`, which checks the MD5 of the record.
- Spin rates: 1.0, 1.22, 1.4, 1.6, 1.8, 2.0, 2.2 and 2.4 times the present one. The case with the Moon is left out, because the tides of the Moon change it over Gyr.
- Starts: eps0 = 1 to 45 deg by 1, psi0 = 0, 90, 180, 270 deg: 180 per solution and spin rate, at t = 0.25 Myr. The interpolation needs 24 samples before the start.
- Length 4.5 Gyr, step 1000 years. Run `half-step` with 500 years on two solutions.
- Epoch: the start is repeated 5, 10 and 15 Myr later on eight solutions (D156).

## Methods

F8 with S8 (PEFRL), both `verified`, Float64. The elements from a state and the sinc interpolation come from amendment D178 of module `spin-precession`. The reader of the files is `/verify/moonless-obliquity-gyr-archive.jl`, the new integration for G1 and G2 `/verify/moonless-obliquity-gyr-nbody.py`. The spin rate is constant: tides of the Sun and changes of the figure of the Earth are left out.

## Metrics

- S60(T), S85(T): for one solution, the share of its 180 starts whose obliquity exceeds 60 or 85 deg before T, on samples every 2000 years. The estimate is the mean over the solutions. Its interval is the 95 percent percentile interval of 10 000 bootstrap samples of solutions, never of single starts, because the starts of a solution share one orbit.
- First time above 65 deg: Kaplan-Meier median over all starts of a spin rate, interval by the same bootstrap.
- Share of variance between solutions: the intraclass correlation of the indicator "exceeds 60 deg", one-way analysis of variance.
- A solution in which the eccentricity of a planet exceeds 0.4 is cut at that time, the limit that its authors state. The cut counts as the end of observation, and the number of cuts is reported.

## Gates, before any orbit of the panel

| ID | Check | Pass |
|----|-------|------|
| G1 | the initial state of one solution integrated 1 Myr into the past, against La2010a: starts 10, 23.44, 30 and 40 deg at spin 1.0 | minimum and maximum of the obliquity within 0.1 deg. This replaces the comparison with the La2004 series, which failed on p50 because of the series |
| G2 | four segments of 20 Myr, one each from 1, 2, 3 and 4 Gyr of four solutions of the panel, computed again from the published states with REBOUND, sampled every 1 kyr, against the interpolation. All solutions agree at t = 0, so segments from there would test one orbit four times | at each spin rate, 360 starts: median difference over the first 3 Myr below 0.01 deg, and the distance between the two distributions of the largest obliquity over 20 Myr (Kolmogorov-Smirnov) below 0.10. The earlier bound, 0.05 deg over 20 Myr, cannot be met at spin 1.22: a start moved by 3e-4 deg fails it as well |
| G3 | the nodal line s6 over the first 50 Myr | within 0.01 arcsec/yr of -26.348 (Laskar2011 Table 6) |
| G4 | every file of the panel: 500 000 snapshots of equal length, finite states, 453 036 steps apart, the masses of p50, and a normal of the orbit at t = 0 along the pole of the ecliptic | all hold; the normal within 1e-5 rad |

If G2 fails, all solutions are sampled again from their states, about one minute per Myr, 100 CPU days for the panel or 5 days on 20 cores, and the owner is asked first.

## Budget

46 080 orbits of 4.5 Gyr, about 0.9 s each: 12 CPU hours, about one hour on 14 threads; the epoch and half-step runs add about as much. Download 40.3 GB into `data/moonless-obliquity-gyr/`, reduced to tables of 20 MB per solution. The archives stay until G2 has passed; whether they are removed then is asked. 181 GB were free before the download.

## Analysis plan

Tables: T1 decisions; T2 S60 and S85 at 0.25, 1, 2 and 4.5 Gyr per spin rate, with intervals; T3 times of first passage; T4 range covered after 0.25, 1, 2 and 4 Gyr; T5 variance between solutions; T6 gates and numerical control.
Figures: F1 S85 against time per spin rate; F2 distribution of S85 over the solutions; F3 the density of the obliquity at spin 1.22.

Robustness, reported and not used for the decisions: Q1 with levels 80 and 84 deg and with limits 0.001 and 0.05; Q2 with 60 and 70 deg; the epoch runs; the two halves of the 32 solutions.

Everything else is exploratory and labelled so.

## Stopping rules

A failed gate stops the study before the panel. A chunk is one solution and spin rate. A record that is not finite marks it as failed, and the analysis then stops without a decision. No solution is added or replaced after the first result.

## Work before the freeze

1. Literature stages 03 and 05 for the sources without a bibliography key (list: topic `moonless-ensembles`, stage 02).
2. The amendment of `spin-precession`, with its tests and verification.
3. A test of the analysis script on artificial data.

## Open points for the owner

Decided on 2026-12-29: 32 solutions. The download into `data/moonless-obliquity-gyr/` was started, stopped by the owner and postponed; it needs a new go-ahead.

1. The spin rates. The letter says "many" and gives no list.
2. D11 lets own integrations of the Solar System start only after P5. This study reads published ones and computes only the short segments of G2.
