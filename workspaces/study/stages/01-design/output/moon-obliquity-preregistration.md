# Preregistration: moon-obliquity

## Header

| Field | Value |
|-------|-------|
| Study slug | moon-obliquity |
| Paper | none; reproduction study added to M7 (D146). The comparison of indicators on this system is a later study |
| Claims | those of LaskarJoutelRobutel1993 ("the letter"), not C1 to C3 |
| Value types | REPRODUCES (H1 to H6), FALSIFIES (H7, bounded form only), NEGATIVE allowed (`/_config/value-types.md`) |
| Decisions | D146 to D152 |
| Git SHA at freeze | parent of the commit that adds this file |
| SHA-256 of this file | recorded at run start in the run manifest, which refuses a file with uncommitted changes |
| Amendment log | none |

Checkpoint. The owner waived the approval questions (D149), so nobody but the author of this file has read it before the freeze.

What was known before the freeze:
- From stage 04 of `spin-precession`, on the final interval: 16 orbits over 18 Myr, among them the present Earth with and without the Moon. H2 and H5 are therefore checks of known numbers, not predictions.
- From the calibration below, on another interval: the zones of the four cases. Its lower edge with the Moon was 53.6 deg, so H1 is at risk. The analysis script was also tested on these orbits: at 1.6, max - min is 11.6 deg at eps0 = 0 and first exceeds 30 deg at eps0 = 24.4 deg (H4b, H4c), and at 1.22 the earliest start above 50 deg needs 4.0 Myr (H6). The tolerances were set from the letter alone and were not widened after the calibration.
- From D148: the range for the future without the Moon.

## Hypotheses

A tolerance of 5 deg on a zone edge covers the word "about" in the letter and the reading of its figures. Zones and edges are defined in "Metrics". Each hypothesis is decided on run `base`, unless its rule names another run.

| ID | Statement of the letter | Decision rule (PASS when) |
|----|-------------------------|---------------------------|
| H1 | With the Moon the chaotic zone is about 60 to 90 deg (Fig. 2) | the main zone has its lower edge in 55 to 65 and its upper edge in 85 to 95 |
| H2 | The present Earth is outside the zone; obliquity 23.3 +/- 1.3 deg; mean precession 50.4712 arcsec/yr (pp. 615, 617) | no start with eps0 up to 50 deg is chaotic except at most 1 percent; at eps0 = 23.4 deg min and max are within 0.2 deg of 22.0 and 24.6; abs(f1 - 50.4712) is below 0.1 (the grid point is 0.04 deg from the true start) |
| H3 | Without the Moon at 1.22 times the present spin the zone goes from near 0 to about 80 (text) or 85 deg (Fig. 3) | the main zone has its lower edge at most 5 and its upper edge in 75 to 90; which of the two printed values is nearer is reported |
| H4 | Without the Moon at 1.6 times the present spin the zone goes to about 85 deg (Fig. 4); from eps0 = 0 the variation is about 10 deg; from eps0 = 4 deg it can exceed 30 deg (p. 615) | three parts, each decided: (a) upper edge in 80 to 90; (b) max - min at eps0 = 0 in 5 to 15; (c) the lowest eps0 with max - min above 30 deg lies in 2 to 6 |
| H5 | Without the Moon at the present spin: precession about 15.6 arcsec/yr, obliquity 15 to 32 deg in 1 Myr (p. 615) | f1 at eps0 = 23.4 deg within 0.3 of 15.6; on the La2004 series, future 1 Myr, min and max within 1 deg of 15 and 32 |
| H6 | At 1.22 a small initial obliquity can exceed 50 deg in a few million years (p. 615) | at least one start with eps0 up to 10 deg in the runs `base`, `psi90`, `psi180`, `psi270` has t50 at most 5 Myr |
| H7 | In the long term the obliquity exceeds 85 deg for many primordial spin rates (p. 617, no time given) | tested in the bounded form "within 250 Myr": for 1.22 and for 1.6, at least 1 percent of the 360 starts of run `long` exceed 85 deg. A FAIL rejects the bounded form only, because the letter names no time; a PASS holds for these two spin rates, not for "many" |

Expectation for H7, from LiBatygin2014a (two strongly chaotic parts joined by a bridge that is crossed in about 2 Gyr): few or no crossings.

## Panel

Grid scan, stage 02 is skipped. System F8 (`/_config/catalogs/systems.md`) on La2010a (Laskar2011), start at t = 0 in the ecliptic and equinox J2000, backward.

- Cases: `moon`; without the Moon at 1.0, 1.22, 1.6 times the present spin rate. No case is tied to an epoch.
- Grid: eps0 = 0 to 170 deg by 0.1 (1701 starts), psi0 = 0.
- Runs, each with all cases and the whole grid, 36 Myr: `base` (step 1000 years); `half-step` (500 years); `psi90`, `psi180`, `psi270` (other psi0); `thin` (orbit table thinned to 2000 years).
- Run `long`: eps0 = 1 to 45 deg by 1, psi0 = 0 to 315 by 45, four cases, 249.9 Myr. Beyond about 50 Myr (Laskar2011) La2010a is a possible orbit, not the history of the Earth.
- Run `future`: the present state without the Moon at the present spin, La2004 series, 1 Myr forward.

## Methods

F8 and S8 (PEFRL), step 1000 years; naff-fma: `window_frequency` with its default window and `weighted_phase_frequency`; all `verified`. Float64. No key of `numerics-defaults.toml` is overridden. Scripts: `/verify/moon-obliquity.jl` (runs), `/verify/moon-obliquity-analysis.py` (tables, decisions), `/verify/moon-obliquity-figures.jl` (figures). The runner of `bin/` has no cell for a driven flow, so the study has its own script (D152).

## Metrics

- Samples every 2000 years. Window 1 is 0 to -18 Myr, window 2 is -18 to -36 Myr (9000 samples each; the obliquity over window 1 includes its last instant, 9001 samples).
- min, mean, max: obliquity over window 1, in deg. t50: time of the first sample above 50 deg in window 1.
- p1, p2: frequency of the largest line of sin(eps) exp(i psi) in each window, arcsec/yr. f1, f2: mean precession rate of each window by the weighted phase advance.
- Diffusion: d = abs(p1 - p2). Roughness of the frequency curve: r = abs(p1(eps0 + 0.1) - 2 p1(eps0) + p1(eps0 - 0.1)), 0 at the two ends.
- A start is chaotic when d > 0.5 or r > 0.5 arcsec/yr.
- Zone: a grid point belongs to a zone when at least half of the up to 11 points within 0.5 deg are chaotic; runs of such points shorter than 0.5 deg are dropped; runs with a gap below 5 deg are merged. The edges are the first and last grid value. The main zone is the longest one.
- H2 uses the share of chaotic starts, not the zones.

Calibration of the threshold 0.5. Orbits on the interval -36 to -72 Myr with eps0 = 0.05 to 169.95 deg, which no run that decides H1 to H6 uses (run `long` passes through it): `moon-obliquity-calibration.tsv`. Starts above 100 deg, outside every zone of the letter, have d up to 0.49 (99th percentile 0.40, case `moon`) and up to 0.10 at 1.0. The roughness has isolated values up to 0.79 there; the rule of half the points removes them. The orbit itself is chaotic, so d never falls to the numerical floor, and a small d is no proof of a regular orbit.

Zones of the calibration with this rule: `moon` 53.6 to 90.2; 1.0: 5.7 to 19.0, 41.5 to 48.9, 57.2 to 80.5; 1.22: 0.1 to 84.8; 1.6: 5.9 to 9.7 and 23.3 to 86.8 deg.

## Budget

40 824 orbits of 36 Myr and 1440 orbits of 249.9 Myr, about 0.25 microseconds per step: about 12 CPU minutes with the frequency analysis, 12 threads.

## Analysis plan

Tables: T1 decisions; T2 zones of every run and case; T3 share of chaotic starts per 10 deg; T4 numerical control, `half-step` and `thin` against `base` (edges; on starts not chaotic in `base`, the 99th percentile of the differences of mean and f1); T5 run `long`: starts above 60 and 85 deg, median times; T6 the present Earth.
Figures: F1 to F3, p1 and min, mean, max against eps0 for `moon`, 1.22 and 1.6, in the form of Figs. 2 to 4 of the letter; F4 the same for 1.0; F5 the largest obliquity of run `long`.

Robustness, reported and not used for the decisions: each of H1, H3 and H4a is repeated on the five other runs. A verdict is called robust when all six runs agree.

Everything else is exploratory and labelled so.

## Stopping rules

No early stop. A chunk is one run and case. A record that is not finite marks it as failed in the manifest, and the analysis then stops without any decision. The runs are deterministic, so a repeat would not help: the cause is found and the repair is an amendment. Changes after the freeze are amendments with a decision number, before the run.
