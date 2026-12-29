# Preregistration: moonless-obliquity-gyr

**DRAFT, not frozen. Nothing has run. Two sources are not verified, one module amendment is missing, and the owner decides the open points at the end first.**

## Header

| Field | Value |
|-------|-------|
| Study slug | moonless-obliquity-gyr |
| Paper | none; idea 28, follows study moon-obliquity |
| Claims | the long-term statement of LaskarJoutelRobutel1993 ("the letter", p. 617); not C1 to C3 |
| Value types | REPRODUCES (Q2, Q3), FALSIFIES (Q1), NEGATIVE allowed (`/_config/value-types.md`) |
| Decisions | D174 |
| Git SHA at freeze | not frozen |
| SHA-256 of this file | not frozen |
| Amendment log | none |

Question. How often does the obliquity of an Earth without the Moon pass 60 and 85 deg within 4.5 Gyr, when the orbit of the Earth is one of many possible orbits instead of a single one?

The orbit of the Earth is predictable for about 50 Myr (Laskar2011). Beyond that, one orbit says nothing about how often an event occurs. H7 of moon-obliquity failed in the form "within 250 Myr" on one orbit; the letter names no time.

What is known before the freeze:
- moon-obliquity, one orbit, 249.9 Myr: at spin 1.22 no start passes 64.6 deg; at 1.6 the passage above 85 deg occurs, always from 23 deg or more.
- LiBatygin2014a: two chaotic parts joined by a bridge from 45 to 65 deg that is crossed in about 2 Gyr (order of magnitude, strictly periodic forcing, precession constant 1e-4 per year). The present study at spin 1.22 has 1.0e-4 per year (15.6/cos 23.4 deg times 1.22 arcsec/yr).
- LissauerBarnesChambers2012 (abstract only): up to 4 Gyr, a range of typically 20 to 25 deg over hundreds of Myr, and never more than 65 percent of the range of the frequency map.
- No orbit of the ensemble below was used in this project.

## The ensemble of orbits

| Source | Content | Use |
|--------|---------|-----|
| Brown and Rein 2020, doi:10.5281/zenodo.4299102 (paper arXiv:2012.05177) | 96 integrations of the Sun and eight planets, 5 Gyr into the future, relativity as a potential, full states every 10 kyr; the runs differ by a shift of Mercury by multiples of 0.38 mm; 1.3 GB each | the forcing of this study |
| Zeebe and Lantink 2024, ZB23-N64 | 64 solutions over the past 3.5 Gyr: eccentricity, inclination, obliquity and climatic precession every 400 years | not usable: the node of the orbit is not in the files, and the model needs it |
| Own integrations with REBOUND | about 37 hours per Gyr and core at a step of 5 days (measured on this computer while other jobs ran) | only for gate G2 |

The published orbits run into the future and the letter speaks of the past. The study therefore makes statements about the chaotic system, not about the history of the Earth.

Sampling. Samples every 10 kyr are coarser than the 1 kyr of La2010. A check on the La2004 series (`/verify/moonless-obliquity-gyr-sampling.jl`) interpolates such samples to 1 kyr with a windowed sinc: the largest error of k, h, q and p is 7e-7, against 6e-5 for a cubic spline. Over 13 Myr half of the starts change by less than 0.001 deg; chaotic starts separate, as they do after any small change. The series has no short-period terms and the published states have them, so gate G2 repeats the check on the real files.

## Hypotheses

| ID | Statement | Decision rule (PASS when) | Expected |
|----|-----------|---------------------------|----------|
| Q1 | In the long term the obliquity exceeds 85 deg for many primordial spin rates (letter, p. 617) | at 4 or more of the 8 spin rates, the lower 95 percent bound of S85(4.5 Gyr) is above 0.01 | open |
| Q2 | The bridge from 45 to 65 deg is crossed in about 2 Gyr (LiBatygin2014a) | at spin 1.22, the median of the first time above 65 deg lies in 0.7 to 6 Gyr, a factor of 3. Undecided when fewer than half of the starts cross within 4.5 Gyr | open |
| Q3 | An orbit covers at most 65 percent of the range of the frequency map in 4 Gyr (LissauerBarnesChambers2012) | at spin 1.0, 99 percent or more of the orbits have max - min of at most 55.25 deg over 4 Gyr (0.65 times 85 deg) | open |
| Q4 | One orbital solution is not enough for a frequency statement | for S60(1 Gyr) at the spin rate where the mean is nearest to 0.5, the lower 95 percent bound of the share of variance between solutions is above 0.05 | PASS |

A FAIL of Q1 rejects "within 4.5 Gyr at these spin rates", not the letter, which names neither.

## Panel

Grid, stage 02 is skipped.

- Solutions: 32 of the 96, drawn with `StableRNG(174)` before any download; the list of file names is written into this file at the freeze.
- Spin rates: 1.0, 1.22, 1.4, 1.6, 1.8, 2.0, 2.2 and 2.4 times the present one. The case with the Moon is left out, because the tides of the Moon change it over Gyr.
- Starts: eps0 = 1 to 45 deg by 1, psi0 = 0, 90, 180, 270 deg: 180 per solution and spin rate, at t = 0.
- Length 4.5 Gyr, step 1000 years. Run `half-step` with 500 years on two solutions.
- Epoch: the start is repeated at 5, 10 and 15 Myr after t = 0 on eight solutions (D156).

## Methods

F8 with S8 (PEFRL), both `verified`, Float64. Missing: a reader for the published files and the sinc interpolation, as an amendment of module `spin-precession` (tests first). The spin rate is constant: tides of the Sun and changes of the figure of the Earth are left out.

## Metrics

- S60(T), S85(T): for one solution, the share of its 180 starts whose obliquity exceeds 60 or 85 deg before T, on samples every 2000 years. The estimate is the mean over the solutions. Its interval is the 95 percent percentile interval of 10 000 bootstrap samples of solutions, never of single starts, because the starts of a solution share one orbit.
- First time above 65 deg: Kaplan-Meier median over all starts of a spin rate, interval by the same bootstrap.
- Share of variance between solutions: the intraclass correlation of the indicator "exceeds 60 deg", one-way analysis of variance.
- A solution in which the eccentricity of a planet exceeds 0.4 is cut at that time, the limit that its authors state. The cut counts as the end of observation, and the number of cuts is reported.

## Gates, before any orbit of the panel

| ID | Check | Pass |
|----|-------|------|
| G1 | the first 1 Myr at spin 1.0 against run `future` of moon-obliquity (La2004 series) | minimum and maximum of the obliquity within 1 deg |
| G2 | four segments of 20 Myr computed again from the published states with REBOUND, sampled every 1 kyr, against the interpolation | the median difference of the obliquity below 0.05 deg |
| G3 | the nodal line s6 over the first 50 Myr | within 0.01 arcsec/yr of -26.348 (Laskar2011 Table 6) |
| G4 | reference frame, and whether "Earth" is the planet or the barycentre with the Moon | the normal of the orbit at t = 0 agrees with La2004 within 1e-4 rad |

If G2 fails, all solutions are sampled again from their states, about 7 days on 20 cores, and the owner is asked first.

## Budget

46 080 orbits of 4.5 Gyr, about 1.1 s each: 14 CPU hours, about one hour on 14 threads. Download 42 GB; each file is reduced to a table of about 16 MB and then removed. 182 GB are free on this computer.

## Analysis plan

Tables: T1 decisions; T2 S60 and S85 at 0.25, 1, 2 and 4.5 Gyr per spin rate, with intervals; T3 times of first passage; T4 range covered after 0.25, 1 and 4 Gyr; T5 variance between solutions; T6 gates and numerical control.
Figures: F1 S85 against time per spin rate; F2 distribution of S85 over the solutions; F3 the density of the obliquity at spin 1.22.

Robustness, reported and not used for the decisions: Q1 with levels 80 and 84 deg and with limits 0.001 and 0.05; Q2 with 60 and 70 deg; the epoch runs; the two halves of the 32 solutions.

Everything else is exploratory and labelled so.

## Stopping rules

A failed gate stops the study before the panel. A chunk is one solution and spin rate. A record that is not finite marks it as failed, and the analysis then stops without a decision. No solution is added or replaced after the first result.

## Work before the freeze

1. Literature stages 02 and 03 for the two sources without a bibliography key, a search for newer ensembles of the obliquity without the Moon, and the full text of LissauerBarnesChambers2012, on which Q3 rests.
2. The amendment of `spin-precession`, with its tests and verification.
3. A test of the analysis script on artificial data.

## Open points for the owner

1. Number of solutions: 32 (42 GB) as proposed, or all 96 (121 GB), which makes the intervals about 1.7 times narrower.
2. The download itself and writing under `data/`.
3. The spin rates. The letter says "many" and gives no list.
4. D11 lets own integrations of the Solar System start only after P5. This study reads published ones and computes only the short segments of G2.
