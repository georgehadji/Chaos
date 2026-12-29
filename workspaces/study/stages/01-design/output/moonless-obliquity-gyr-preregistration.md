# Preregistration: moonless-obliquity-gyr

## Header

| Field | Value |
|-------|-------|
| Study slug | moonless-obliquity-gyr |
| Paper | none; idea 28, follows study moon-obliquity |
| Claims | the long-term statement of LaskarJoutelRobutel1993 ("the letter", p. 617); not C1 to C3 |
| Value types | REPRODUCES (Q2, Q3), FALSIFIES (Q1), NEGATIVE allowed (`/_config/value-types.md`) |
| Decisions | D174, D178, D179 |
| Git SHA at freeze | parent of the commit that adds this line |
| SHA-256 of this file | recorded in the gates file and in the run manifest; both scripts refuse a file with uncommitted changes |
| Amendment log | none |

Checkpoint. The owner approved the design on 2026-12-29 (D179), before any orbit of the panel was read. A second reader (subagent) had compared the design with the scripts. It found no fault in the computation, but gaps in the rules of Q2, Q3 and Q4; the owner approved the changed rules separately. Its other remarks on wording, tables and safeguards are worked in.

Question. How often does the obliquity of an Earth without the Moon pass 60 and 85 deg within 4.5 Gyr, when the orbit of the Earth is one of many possible orbits instead of a single one?

The orbit of the Earth is predictable for about 50 Myr (Laskar2011). Beyond that, one orbit says nothing about how often an event occurs. H7 of moon-obliquity failed in the form "within 250 Myr" on one orbit; the letter names no time.

What is known before the freeze:
- moon-obliquity, one orbit, 249.9 Myr: at spin 1.22 no start passes 64.6 deg; at 1.6 the passage above 85 deg occurs, always from 23 deg or more.
- LiBatygin2014a: two chaotic parts joined by a bridge from 45 to 65 deg that is crossed in about 2 Gyr (order of magnitude, strictly periodic forcing, precession constant 1e-4 per year). The present study at spin 1.22 has 1.0e-4 per year (15.6/cos 23.4 deg times 1.22 arcsec/yr).
- LissauerBarnesChambers2012 (text read): a range of typically 20 to 25 deg over hundreds of Myr, and never more than 65 percent of the range of the frequency map (0 to 85 deg). Three orbital solutions; one run covers 4 Gyr, from -2 to +2 Gyr, most others less than 2 Gyr. It expects a wider range only after times that may exceed the life of a star like the Sun.
- A search of 2026-12-29 (topic `moonless-ensembles`) found no probability and no crossing time over an ensemble of orbits.
- ZeebeLantink2024: in about 40 percent of 64 solutions over 3.5 Gyr the line g2 - g5 becomes unstable for some time. One orbit is therefore not typical over such times.
- Kreyche2020: a moonless planet that rotates backwards on an eccentric orbit can change its obliquity by up to 35 deg. This study starts only at 1 to 45 deg and says nothing about such planets.
- Design checks on solution p50, which is not in the panel: the first 33 Myr of its orbit, and starts of 1 to 45 deg over its first 30 Myr (section "Design checks on p50", and the tests of the scripts). No other solution was opened. The tests showed what 15 Myr do, from four start times and with half the step: of 180 starts per spin rate, none passes 60 deg at 1.0 and 1.22, 6 to 13 at 1.4, 48 to 54 at 1.6, 24 to 29 at 1.8 and 2 to 16 at 2.0 to 2.4. Two starts in all pass 85 deg, one at 2.2 and one at 2.4. The solutions of the panel are almost equal over this time, so these numbers hold for them as well.

## The ensemble of orbits

| Source | Content | Use |
|--------|---------|-----|
| BrownRein2020b (data), BrownRein2020a (paper) | 96 integrations of the Sun and eight planets, 5 Gyr into the future, relativity as a potential, full states every 10 kyr; the runs differ by a shift of Mercury by multiples of 0.38 mm; 1.26 GB each, CC BY 4.0. The Earth is one body with the mass of the Earth and the Moon; the Moon itself is not in the model | the forcing of this study |
| ZeebeLantink2024, data set ZB23-N64 | 64 solutions over the past 3.5 Gyr: eccentricity, inclination, obliquity and climatic precession every 400 years | not usable: the node of the orbit is not in the files, and the model needs it |
| Own integrations with REBOUND | about 37 hours per Gyr and core at a step of 5 days (measured on this computer while other jobs ran) | only for gates G1 and G2 |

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
| cost | 1.75 s per orbit of 4.5 Gyr with the run script |

## Hypotheses

| ID | Statement | Decision rule (PASS when) | Expected |
|----|-----------|---------------------------|----------|
| Q1 | In the long term the obliquity exceeds 85 deg for many primordial spin rates (letter, p. 617) | at 4 or more of the 8 spin rates, the lower 95 percent bound of S85(4.5 Gyr) is above 0.01 | open |
| Q2 | The bridge from 45 to 65 deg is crossed in about 2 Gyr (LiBatygin2014a) | at spin 1.22, the median of the first time above 65 deg lies in 0.7 to 6 Gyr, a factor of 3. When the median is not reached within 4.5 Gyr: FAIL if the upper 95 percent bound of the share that crossed is below 0.405 and a solution was seen to the end, else undecided | open |
| Q3 | A spin axis covers at most 65 percent of the range of the frequency map in 4 Gyr (LissauerBarnesChambers2012) | at spin 1.0, 99 percent or more of the starts, all solutions together, have max - min of at most 55.25 deg over 4 Gyr (0.65 times 85 deg). Undecided when no solution reaches 4 Gyr. The source has one run of that length, so the same share after 1 and 2 Gyr is reported beside it | open |
| Q4 | One orbital solution is not enough for a frequency statement | for S60(1 Gyr) at the spin rate where the mean is nearest to 0.5, the lower 95 percent bound of the share of variance between solutions is above 0.05. The spin rate is chosen once, from the means; at a tie the lowest. Undecided when no variance is left to divide | PASS |

A FAIL of Q1 rejects "within 4.5 Gyr at these spin rates", not the letter, which names neither.

The limit 0.405 of Q2: at a constant rate of crossing with a median of 6 Gyr, 40.5 percent of the starts cross within 4.5 Gyr. The source calls the part from 0 to 45 deg strongly chaotic, so all starts are taken to feed the bridge.

## Panel

Grid, stage 02 is skipped.

- Solutions: 32 of the 96, the first of `shuffle(StableRNG(174), ids)` with the ids in ascending order, drawn on 2026-12-29 before any file was fetched (owner: "Yes" to the proposal with 32): m1150, m1115, m915, m850, m785, m715, m615, m585, m515, m450, m385, m285, m215, m25, m15, p15, p115, p250, p285, p315, p350, p415, p485, p585, p675, p685, p850, p985, p1015, p1075, p1085, p1150. Script: `/verify/moonless-obliquity-gyr-download.py`, which checks the MD5 of the record.
- Spin rates: 1.0, 1.22, 1.4, 1.6, 1.8, 2.0, 2.2 and 2.4 times the present one. The case with the Moon is left out, because the tides of the Moon change it over Gyr.
- Starts: eps0 = 1 to 45 deg by 1, psi0 = 0, 90, 180, 270 deg: 180 per solution and spin rate, at t = 0.3 Myr. The interpolation needs 24 samples before the start, so its table begins at 250 004 years.
- Length 4.5 Gyr from the start, step 1000 years. Run `half-step` with 500 years on two solutions, m1150 and p115 (places 1 and 17 of the list above).
- Epoch: the start is repeated 5, 10 and 15 Myr later on eight solutions (D156): places 1, 5, 9 and so on, m1150, m785, m515, m215, p115, p350, p675 and p1015.

## Methods

F8 with S8 (PEFRL), both `verified`, Float64. The elements from a state and the sinc interpolation come from amendment D178 of module `spin-precession`. The reader of the files is `/verify/moonless-obliquity-gyr-archive.jl`, the new integration for G1 and G2 `/verify/moonless-obliquity-gyr-nbody.py`. The spin rate is constant: tides of the Sun and changes of the figure of the Earth are left out.

## Metrics

- S60(T), S85(T): for one solution, the share of its 180 starts whose obliquity exceeds 60 or 85 deg before T, on samples every 2000 years. The estimate is the mean over the solutions. Its interval is the 95 percent percentile interval of 10 000 bootstrap samples of solutions (numpy `default_rng`, seed 174), never of single starts, because the starts of a solution share one orbit.
- First time above 65 deg: Kaplan-Meier median over all starts at spin 1.22, and the Kaplan-Meier share that crossed within 4.5 Gyr, intervals by the same bootstrap. For the other spin rates and levels the quartiles are given without an interval.
- Share of variance between solutions: the intraclass correlation of the indicator "exceeds 60 deg", one-way analysis of variance. A solution cut before T is left out, because the starts that it did not observe would count as a difference between solutions. Q4 is undecided if a bootstrap sample has no variance at all.
- A solution in which the eccentricity of a planet exceeds 0.4 is cut at that time, the limit that its authors state. The cut counts as the end of observation, and the number of cuts is reported. In S60 and S85 a start that has not passed the level before the cut counts as not passed, which can only lower the share. In the Kaplan-Meier curve it is censored. For a range over T, a solution cut before T is left out.

## Gates, after the freeze and before any orbit of the panel

Script: `/verify/moonless-obliquity-gyr-gates.jl`. The run script refuses to start unless all four passed under the frozen text, and the files, the library and the scripts are the same.

| ID | Check | Pass |
|----|-------|------|
| G1 | the initial state of m1150 integrated 1 Myr into the past, against La2010a: starts 10, 23.44, 30 and 40 deg at spin 1.0, initial angle 0 | minimum and maximum of the obliquity within 0.1 deg. This replaces the comparison with the La2004 series, which failed on p50 because of the series |
| G2 | four segments of 20 Myr, from 1 Gyr of m1150, 2 Gyr of m515, 3 Gyr of p115 and 4 Gyr of p675 (places 1, 9, 17 and 25), computed again from the published states with REBOUND, sampled every 1 kyr, against the interpolation. The missing half drift is added to the state; on p50 the elements then agree with the file to 3e-6 over 0.1 Myr. All solutions agree at t = 0, so segments from there would test one orbit four times | at each spin rate, 360 starts on each of the four segments, taken together: median over the starts of the median difference in the first 3 Myr below 0.01 deg, and the distance between the two distributions of the largest obliquity over 20 Myr (Kolmogorov-Smirnov) below 0.10. The earlier bound, 0.05 deg over 20 Myr, cannot be met at spin 1.22: a start moved by 3e-4 deg fails it as well. One segment alone has 360 starts, and two equal distributions then differ by 0.10 in 1 of 20 cases; with 1440 starts that level is 0.05. The values per segment are reported |
| G3 | every file of the panel: the nodal line s6 over the first 50 Myr | within 0.01 arcsec/yr of -26.348 (Laskar2011 Table 6) |
| G4 | every file of the panel: 500 000 snapshots of equal length, finite states, 453 036 steps apart, the masses of p50, and a normal of the orbit at t = 0 along the pole of the ecliptic | all hold; the normal within 1e-5 rad |

If G2 fails, the study stops. The way on would be to sample all solutions again from their states, about one minute per Myr, 100 CPU days for the panel or 5 days on 20 cores. That needs an amendment and the approval of the owner. A file that differs from the MD5 of the record is fetched again and is no failed gate; all 96 files of the record have the same length.

## Budget

One solution at eight spin rates takes 225 to 270 s on 14 threads (measured on p50). The runs add up to 60 such units: 32 for the base run, 24 for the later starts and 4 for the half step, so about 4 hours. The gates take about 30 minutes. Download 40.3 GB into `data/moonless-obliquity-gyr/`; 181 GB were free before it. The run reads the archives directly and writes about 10 MB of tables. The archives stay until the study is closed; whether they are removed then is asked.

## Analysis plan

Tables: T1 decisions; T2 S60 and S85 at 0.25, 1, 2 and 4.5 Gyr per spin rate, with intervals; T3 times of first passage; T4 range covered after 0.25, 1, 2 and 4 Gyr; T5 variance between solutions; T6 gates and numerical control.
Figures: F1 S60 and S85 against time per spin rate; F2 distribution of S85 over the solutions; F3 the density of the obliquity at spin 1.22.

Robustness, reported and not used for the decisions: Q1 with levels 80 and 84 deg and with limits 0.001 and 0.05; Q2 with 60 and 70 deg; the epoch runs; the two halves of the 32 solutions, taken alternately from the list. The half step has no limit: T6 reports it, and it changes no decision.

Everything else is exploratory and labelled so.

Scripts: `/verify/moonless-obliquity-gyr.jl` (runs), `/verify/moonless-obliquity-gyr-analysis.py` (tables, decisions), `/verify/moonless-obliquity-gyr-figures.jl`. The analysis has a self-check: artificial files with a known answer, one solution cut at 1.5 Gyr, one changed file, and the estimators against closed forms.

## Stopping rules

A failed gate stops the study before the panel. A chunk is one run of one solution at all eight spin rates. A record that is not finite marks it as failed, and the analysis then stops without a decision. No solution is added or replaced after the first result.

## Decided by the owner

- 32 solutions (2026-12-29). The download into `data/moonless-obliquity-gyr/` was started, stopped by the owner and postponed; it needs a new go-ahead.
- The eight spin rates (2026-12-29). The letter says "many" and gives no list.
- D11 lets the Solar System stage start only after P5. This study is an exception: it reads published orbits and computes only the short segments of G1 and G2.

Order after the freeze: download, gates, run.
