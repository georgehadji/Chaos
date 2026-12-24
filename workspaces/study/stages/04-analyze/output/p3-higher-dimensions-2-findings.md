# Findings of study p3-higher-dimensions-2 (stage 04)

Tables: `p3-higher-dimensions-2-tables.md` (T1 to T15). Plan: the frozen preregistration with Amendments A1 to A3. Header SHA-256 `70780e49...6e29e`, git commit `3f97c7f`, bootstrap seed 20261012.

| Claim | Program verdict |
|---|---|
| H1 | INCONCLUSIVE |
| H2 | INCONCLUSIVE |
| H3 | FALSIFIED (through H3c) |
| H2c (reported apart) | SUPPORTED |
| RP4 (reproduction check) | FAIL |
| H4 | descriptive, no verdict |

No claim of novelty is made.

## A. Run and sets

- 475 chunks, 20 failed. All 20 are `clv` chunks, which are exempt from the stop rule. 15976 items.
- Control gate passed: the largest error over all controls and methods is 5.181e-6 (bound 1e-4).
- No orbit was excluded from the labels (T15).

| family | R | W | S | U | W1 | W2 |
|---|---|---|---|---|---|---|
| Y3 | 56 | 30 | 111 | 3 | 8 | 22 |
| Y4 | 55 | 47 | 457 | 4 | 16 | 31 |
| F3 | 77 | 12 | 104 | 7 | 8 | 4 |

F3 has 12 W orbits, below `min_set` 20. Every rule on W is not decidable for F3. Two families (Y3, Y4) remain for those rules.

## B. Confirmatory decisions

Intervals are those of the tables, at level 1 - 0.05/m_H (m_H1 = 9, m_H2 = 11, m_H3 = 12). A sub-rule is SUPPORTED if every decidable family supports it, and FALSIFIED if one decidable family falsifies it.

### H1: INCONCLUSIVE

**H1a and H1b (A1 item 1): SUPPORTED.** Rule: fraction of orbits with difference <= 1e-8, exact interval, lower limit >= 0.95. In each family every orbit passes (value 1.0), for both statistics (T3).

| family | n | interval | verdict |
|---|---|---|---|
| Y3 | 197 | [0.9706, 1.0] | SUPPORTED |
| Y4 | 559 | [0.9895, 1.0] | SUPPORTED |
| F3 | 193 | [0.9700, 1.0] | SUPPORTED |

The largest Delta_QR is 1.002e-10 (y4-n10-s). The largest L1 against L5 difference is 1.491e-12.

**H1c (A1 item 2): INCONCLUSIVE.** Rule: Q_agr (median agreement time on W over S), two thresholds (10, 3).

| family | Q_agr | interval | n | verdict |
|---|---|---|---|---|
| Y3 | 4.467 | [1.778, 112.1] | 141 | INCONCLUSIVE: value below 10, upper limit not below 3 |
| Y4 | 8.916 | [3.164, 39.83] | 504 | INCONCLUSIVE: value below 10, upper limit not below 3 |
| F3 | 0.9487 | [0.5012, 11.46] | 116 | NOT DECIDABLE (W = 12) |

W1 and W2 differ (T4, no rule). Q_agr is 0.0562 (W1) and 6.352 (W2) in Y3, 2.240 and 35.50 in Y4, 0.8400 and 10.80 in F3. Median n_agr in steps for W1 and W2: 316 and 35717 (Y3), 1122 and 17783 (Y4). So the slow agreement in W comes mostly from W2.
The old statistic Q_conv is reported without a rule: 1.995 (Y3), 8.913 (Y4), 1.058 (F3).

eps_pair is reported without a rule (T5). The share of items above the diagnostics threshold is 0.0 in every group.

### H2: INCONCLUSIVE

**H2a M_W: INCONCLUSIVE.** Rule: median R(n_H2) on W, two thresholds (0.10, 0.05).

| family | M_W | interval | n | verdict |
|---|---|---|---|---|
| Y3 | 0.1279 | [0.05074, 0.2029] | 30 | SUPPORTED |
| Y4 | 0.02082 | [0.008275, 0.1004] | 47 | INCONCLUSIVE: value below 0.10, upper limit not below 0.05 |
| F3 | 0.1579 | [0.08840, 1.107] | 12 | NOT DECIDABLE |

**H2a M_W / M_S: SUPPORTED.** Rule: two thresholds (3, 1.5).

| family | ratio | interval | n | verdict |
|---|---|---|---|---|
| Y3 | 4.842 | [1.726, 102.1] | 141 | SUPPORTED |
| Y4 | 8.480 | [3.255, 41.65] | 504 | SUPPORTED |
| F3 | 0.8715 | [0.4367, 6.209] | 116 | NOT DECIDABLE |

The Y3 verdict is borderline: its lower limit 0.05074 is just above the threshold 0.05, and an independent bootstrap with another random stream gives INCONCLUSIVE (section C; E3 in section D). The verdict of H2a M_W and of H2 is INCONCLUSIVE either way, because of Y4.

W1 and W2 differ (T6, no rule). M_W is 0.001348 (W1) and 0.1638 (W2) in Y3, 0.004294 and 0.08680 in Y4. The ratio is 0.0511 and 6.203 in Y3, 1.748 and 35.34 in Y4.

**H2b (A1 item 3, F3 only): INCONCLUSIVE.** Rule per set: SUPPORTED if the interval of d excludes 0 and its end nearer to 0 is at least 3 times the upper limit of E_eff. FALSIFIED if the interval of d contains 0 and lies inside +-0.05 m_ref. A d_0 interval that excludes 0 forces INCONCLUSIVE.

| set | d [interval] | d_0 [interval] | E_eff (upper limit) | n | verdict |
|---|---|---|---|---|---|
| S | -0.0003917 [-0.002962, 0.001967] | -3.921e-5 [-0.002415, 0.002325] | 7.458e-6 (2.767e-5) | 104 | INCONCLUSIVE |
| W | -0.005090 [-0.01145, 0.0002779] | -0.002724 [-0.007071, 0.002372] | 3.604e-6 (1.314e-4) | 12 | NOT DECIDABLE |

On S, m_ref = 0.03388, so the band is +-0.001694. The interval of d contains 0, so the rule is not SUPPORTED. Its lower limit -0.002962 is outside the band, so it is not FALSIFIED. The d_0 interval contains 0.
Reported without a rule: Q_IE is 209.8 (S) and 1412 (W). The slopes of the integrator deviation against step have intervals that all contain 0 (T7). E_eff with the order 2 continuous QR is 0.006184 (S). See `p3-higher-dimensions-2-fig-F2.pdf`.

### H2c: SUPPORTED (reported apart from H2)

Rules (A1 item 4), pooled F3 starts at T_c = 125, n = 200 (T8).

| statistic | value | interval | threshold | verdict |
|---|---|---|---|---|
| slope, order 2 | 1.849 | [1.713, 1.940] | >= 1.25 | SUPPORTED |
| slope, order 4 | 5.002 | [4.858, 5.164] | >= 3.25 | SUPPORTED |
| rho_int | 0.9993 | [0.9989, 1.0001] | inside [0.5, 2] | SUPPORTED |

This confirms a known property of the module. The rule (horizon and single threshold) was set after test values were seen (A1 item 4). At T = 1000 (reported) the slopes are 1.286 [1.200, 1.390] and 4.964 [4.809, 5.115]. See `p3-higher-dimensions-2-fig-F2.pdf`.

### H3: FALSIFIED

H3 is falsified by H3c. H3a and H3b are INCONCLUSIVE.

**H3a U: INCONCLUSIVE.** Rule: share of W orbits with unequal verdicts at b_P = 1600, two thresholds (0.20, 0.10).
**H3a A_min: INCONCLUSIVE.** Rule: upper limit of the smallest pairwise agreement <= 0.80.

| family | n (W) | U [interval] | U verdict | A_min [interval] | A_min verdict |
|---|---|---|---|---|---|
| Y3 | 30 | 0.1667 [0.03083, 0.4312] | INCONCLUSIVE: value below 0.20, upper limit not below 0.10 | 0.8667 [0.6667, 1.0] | INCONCLUSIVE: 0.80 inside the interval |
| Y4 | 45 | 0.4889 [0.2775, 0.7031] | SUPPORTED | 0.5778 [0.3556, 0.7556] | SUPPORTED |
| F3 | 10 | 0.1 [0.00021, 0.5896] | NOT DECIDABLE | 0.9 [0.6, 1.0] | NOT DECIDABLE |

Negative control (U on S): 0.4 [0.2699, 0.5408], n = 110 (Y3). 0.08150 [0.04912, 0.1249], n = 454 (Y4). 0.5682 [0.4108, 0.7164], n = 88 (F3).
In Y3 and F3, U on S is larger than U on W (0.40 against 0.17, 0.57 against 0.10). The control does not behave as a negative control there. The disagreement at b_P is not specific to weak chaos in these families. On F3, b_P = 1600 steps is only 80 time units.
W1 and W2 (no rule): U is 0.125 and 0.1818 in Y3, 0.7333 and 0.3667 in Y4, 0.0 and 0.25 in F3.

**H3b (A1 item 5): INCONCLUSIVE.** Rule: Q = largest over smallest median detection time on S, two thresholds (10, 3).

| family | Q | interval | n | verdict |
|---|---|---|---|---|
| Y3 | 5.013 | [2.239, 15.88] | 111 | INCONCLUSIVE: value below 10, upper limit not below 3 |
| Y4 | 2.52 | [1.969, 3.16] | 457 | INCONCLUSIVE: the upper limit 3.16 is just not below 3 |
| F3 | 3.162 | [2.239, 4.739] | 104 | INCONCLUSIVE: value below 10, upper limit not below 3 |

The GALI_4 median on S is censored in Y3 (66 of 111 orbits) and F3 (104 of 104), at N_c = 1600. A censored median does not enter the minimum of Q (T11).

**H3c (A1 item 6, N = 2 only): FALSIFIED.** Rule: fraction of regular orbits with all three slopes within 0.5 of (0, -2, -4) over n in [100, 1000], exact interval, >= 0.80. In every family the upper limit is below 0.80.

| family | fraction | interval | n | verdict |
|---|---|---|---|---|
| Y3 | 0.3036 | [0.1465, 0.5019] | 56 | FALSIFIED |
| Y4 | 0.5556 | [0.3554, 0.7437] | 54 | FALSIFIED |
| F3 | 0.02597 | [0.00086, 0.1273] | 77 | FALSIFIED |

Identified torus dimension (T12, all regular orbits): 2 for 17 of 56 (Y3), 30 of 55 (Y4), 2 of 77 (F3). No dimension is assigned to 38, 24 and 70 orbits. The study makes no statement on N >= 3. See `p3-higher-dimensions-2-fig-F3.pdf`.

### RP4: FAIL

RP4 is a reproduction check and enters no hypothesis (T2).

| part | rule | passing | share | verdict |
|---|---|---|---|---|
| a | regular slopes in [-0.1, 0.1], [-2.3, -1.7], [-4.3, -3.7], share >= 0.8 | 12 of 93 | 0.1290 | FAIL |
| b | decay rate within 30 percent of the gap sum, share >= 0.8 | 13 of 221 | 0.0588 | FAIL |

No chaotic orbit of these cells lacks a fit. The median exponents of y4-n2-w are 0.07049 and 0.01450, beside 0.07 and 0.008 of the source (no pass rule).

### H4: descriptive, no decision

Angle theta_min between unstable and stable CLV spans (T13). See `p3-higher-dimensions-2-fig-F4.pdf`.
Of 963 `clv` orbits, 787 have angles, 175 are lost with a pilot error and 1 is lost with an unstable set error (f3-e12, class R). The table below omits U orbits.

| family, set | with angles / orbits | lost | median | q10 | q90 | share below 1e-2 | cap bound |
|---|---|---|---|---|---|---|---|
| Y3 W | 22 / 30 | 8 | 0.004647 | 0.0005438 | 0.1004 | 0.6753 | 22 |
| Y3 S | 95 / 111 | 16 | 0.03877 | 0.001732 | 0.5628 | 0.3889 | 54 |
| Y3 R | 42 / 56 | 14 | 0.0001703 | 3.672e-5 | 0.001291 | 0.9503 | 42 |
| Y4 W | 35 / 47 | 12 | 0.004048 | 0.0001697 | 0.04040 | 0.6907 | 31 |
| Y4 S | 431 / 457 | 26 | 0.09664 | 0.01297 | 0.5437 | 0.07812 | 117 |
| Y4 R | 35 / 55 | 20 | 7.271e-5 | 2.363e-5 | 0.0004899 | 0.9706 | 35 |
| F3 W | 8 / 12 | 4 | 0.003043 | 0.001506 | 0.006322 | 0.9916 | 8 |
| F3 S | 68 / 104 | 36 | 0.004494 | 0.002018 | 0.4258 | 0.7986 | 68 |
| F3 R | 42 / 77 | 35 | 0.003411 | 0.001302 | 0.2678 | 0.7738 | 42 |

"Cap bound" counts orbits where the transient cap of 20000 handoffs bound (`n_f < transient_factor n_star`). It binds on every orbit with angles in the R sets, in Y3 W and in F3, on 31 of 35 in Y4 W, and on 171 of 526 in the S sets of the maps. Those angles may not be converged. On the maps, R has smaller angles than S. The 1 and 50 percent quantiles, the shares below 1e-3 and the slopes are in T13.

## C. Deviations and limits

Deviations listed by the tables file:
- The horizons of the parameter table are checked against the run block of the preregistration, whose hash is in the manifest (the manifest holds no run block).
- A chunk hash is the plan hash of the manifest entry and the root attribute `chunk_hash`. The bytes of a chunk are not hashed against the manifest.
- Overrides recorded in the manifest: none.

The seed-independent parts were checked against two independent Python implementations (`verify/analysis-d136-oracle.py`, `verify/analysis-d136-rules.py`) on the real store: no mismatch in a value or a count. Of 38 verdict lines one differs, H2a M_W of Y3 (section B). The first implementation predates Amendment A3; with the A3 rule for lost `clv` orbits put into a scratch copy, every value of T13 agrees too. A second run of the analysis gave byte-identical files.

No threshold was changed after the data of the study. Amendments A1 to A3 were made before the first chunk. A1 was written after test orbits were seen, disjoint from the panel. The readings P143 to P150 are listed in the tables file.

Limits:
- 20 `clv` chunks failed. H4 loses orbits, more of them in R and F3.
- F3 has too few W orbits for any rule on W.
- H3c covers N = 2 only. The panel is one draw: two parameter pairs for Y3, two regimes per N for Y4, two energies for F3.
- W has 30 orbits in Y3 and 47 in Y4, so the intervals of every rule on W are wide.
- The CQR cost ratio is 0.393 (f3-e12) and 0.401 (f3-e8) of discrete RGS (T14, recorded only).

## D. Exploratory (decides nothing, windows chosen after the data were seen)

This section is exploratory, decides nothing, and its windows were chosen after the data were seen. Script: `verify/p3-higher-dimensions-2-exploratory.jl`. It does not change H3c or RP4.

**E1. Slope window (H3c, RP4a).** Median slopes of ln GALI_2, 3, 4 on regular orbits, N = 2, and share with all three within 0.5 of (0, -2, -4).

| family | window (steps) | n | median slopes | share |
|---|---|---|---|---|
| Y3 | [100, 1000] | 56 | -0.09, -1.88, -3.80 | 0.304 |
| Y3 | [100, 2000] | 56 | -0.07, -1.92, -3.85 | 0.536 |
| Y3 | [300, 2000] | 56 | -0.02, -1.85, -3.74 | 0.429 |
| Y4 | [100, 1000] | 54 | -0.07, -1.97, -3.93 | 0.556 |
| Y4 | [100, 2000] | 54 | -0.05, -1.99, -3.95 | 0.630 |
| Y4 | [300, 2000] | 54 | -0.04, -1.99, -3.91 | 0.500 |
| F3 | [100, 1000] | 77 | -0.15, -1.27, -2.47 | 0.026 |
| F3 | [1000, 10000] | 77 | -0.02, -2.00, -3.95 | 0.597 |
| F3 | [2000, 20000] | 77 | -0.02, -1.98, -3.92 | 0.675 |
| F3 | [10000, 100000] | 77 | -0.02, -2.00, -4.00 | 0.818 |

The results are consistent with this reading. The window is counted in steps. On F3 (step 1/20) [100, 1000] is only 5 to 50 time units, before the power law sets in (`p3-higher-dimensions-2-fig-F3.pdf`). On the maps the medians are close to the law, but single-orbit slopes over one decade scatter.

**E2. Decay rates (RP4b).** Ratio of measured to predicted rate for orbits not in R: quartiles and share within 30 percent. "End" uses the spectrum at N_1. "Local" uses the finite-time spectrum at the end of the fit range.

| cells | k | n | end: quartiles, share | local: quartiles, share |
|---|---|---|---|---|
| Y3 | 2 | 141 | 0.30 0.76 1.18, 0.35 | 0.78 0.94 1.12, 0.72 |
| Y3 | 3 | 144 | 0.30 0.80 1.22, 0.33 | 0.68 0.79 0.92, 0.63 |
| Y3 | 4 | 144 | 0.45 0.96 1.60, 0.23 | 0.63 0.70 0.87, 0.49 |
| y4-n2-w | 2 | 80 | 0.28 0.67 1.09, 0.29 | 0.81 0.94 1.13, 0.79 |
| y4-n2-w | 3 | 83 | 0.36 0.63 1.37, 0.19 | 0.64 0.75 0.88, 0.60 |
| y4-n2-w | 4 | 83 | 0.27 0.93 1.71, 0.14 | 0.62 0.73 0.82, 0.54 |

The fit ranges end after a median of 178 to 6310 steps, against N_1 = 1048576. This is consistent with RP4b comparing a short-time rate with long-time exponents. E2 includes the 6 orbits with label U, which RP4b leaves out; at k = 2, 6 orbits have fewer than three recorded points in the fit range and are not counted.

**E3. Seed sensitivity (H2a M_W, Y3).** With 2000000 bootstrap replicates the lower limit is 0.05074, the value of the program. With 10000 replicates, as in the plan, 68 percent of 400 seeds give a lower limit of at least 0.05, and the others do not. The verdict SUPPORTED for this family therefore depends on the seed.

What this does not show:
- The maps stay below the 0.80 share in every window tried.
- The F3 share of 0.818 in the last window was found after looking. It is not a pass.
- With the local spectrum every share in E2 is still below 0.80. The local spectrum does not remove the failure.

## Regenerate

```
julia --project=. bin/chaoslab.jl analyze workspaces/study/stages/01-design/output/p3-higher-dimensions-2-preregistration.md
julia --project=verify verify/p3-higher-dimensions-2-figures.jl
julia --project=. verify/p3-higher-dimensions-2-exploratory.jl
```

The first two rebuild the tables and figures F1 to F4 (F1: finite-time spectra). The third prints the numbers of section D.
