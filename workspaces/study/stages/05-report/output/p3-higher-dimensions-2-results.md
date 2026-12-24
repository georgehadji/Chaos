# Results: study p3-higher-dimensions-2

## Pointer key

Every number carries a pointer in square brackets.

- `[T1]` to `[T15]`: sections of `workspaces/study/stages/04-analyze/output/p3-higher-dimensions-2-tables.md`. `[tables header]`, `[Decisions]`, `[Readings]`, `[Deviations]` are the blocks of that name.
- `[findings X]`: section X of `workspaces/study/stages/04-analyze/output/p3-higher-dimensions-2-findings.md` (owner-approved).
- `[manifest: field]`: a field of `workspaces/study/stages/03-run/output/p3-higher-dimensions-2-manifest.json`.
- `[prereg: part]`: the frozen preregistration `workspaces/study/stages/01-design/output/p3-higher-dimensions-2-preregistration.md`, with Amendments A1 to A3.
- A rule pointer on a table covers the rule column of that table.

## Header

Study slug: p3-higher-dimensions-2 [manifest: study].

| Item | Value | Pointer |
|---|---|---|
| Preregistration header SHA-256 | 70780e49ec4384a2b7858f3d74db972a92776b0b4abead1ee4aeced16e66e29e | [tables header], [manifest: prereg.header] |
| Preregistration SHA-256 at start and end of the run | equal to the header hash | [manifest: prereg.sha256_start, prereg.sha256_end] |
| Panel SHA-256 (start and end equal) | 1bf8b9c279ae6a01b179d87caaf2b7c7e085909044e3826aa8ff708161fd2e26 | [manifest: panel.sha256_start, panel.sha256_end] |
| Manifest SHA-256 | fde0b0d1ae36508616d5bfcefe65e8c2c1e2264bd3e3ec33f6ffbad0c1decbca | [tables header] |
| Parameter file SHA-256 | 57db490e2ad6290c113d5bb7e8516f2b638ccb42d7a8d62d342d4b11fa98643f | [tables header] |
| Plan hash | 4b69342f4f1f9ca3855f491fe6484a3327009271cdc61a52198a9785fc9d5ae1 | [tables header], [manifest: plan_sha256] |
| Run git commit | ffea033c84fe92daf5332ed6c2aca8ec6877dae1 (clean) | [manifest: git.sha, git.clean] |
| Analysis git commit | 3f97c7fb3ec5071af176962cb7847b532e3148e2 | [tables header] |
| Versions | Julia 1.13.2, module 0.2.0, HDF5 2.2.0 | [manifest: versions] |
| Threads | 23 used of 23 available, 24 cores | [manifest: threads, host.cores] |
| Wall time | 7947 s, cap 24 h | [manifest: wall] |
| Chunks | 475, of which 20 failed, all `clv` (exempt from the stop rule) | [findings A], [manifest: chunks[].status] |
| Items | 15976 | [manifest: plan_counts.items] |
| Backend | cpu | [manifest: device, backend_table] |
| Control stops | none | [manifest: control_stops] |
| Bootstrap seed | 20261012 | [tables header] |

The control gate passed: the largest error over all controls and methods is 5.181e-6, bound 1e-4 [T2]. No orbit was excluded from the labels [T15].

## What the study tested

The study tests three claims on the Lyapunov spectrum and chaos indicators in dimensions 4 to 20 and on flows [prereg: Header]. H1 asks whether QR methods and Benettin's method agree on the spectrum [@Benettin1980a; @Benettin1980b], and after what time. H2 asks how much finite-time estimates differ, including integrator effects on the flow F3 and the bias of the continuous QR [@Dieci1997]. H3 asks whether chaos indicators disagree: GALI_k [@Skokos2007] (GALI_2 read as SALI [@Skokos2001]), MEGNO [@CincottaSimo2000], FLI [@Froeschle1997] and OFLI on F3 [@Fouchard2002]; and whether the published GALI laws hold [@Skokos2007; @SkokosManos2016]. H4 describes covariant Lyapunov vectors [@Ginelli2007] and decides nothing.

Value types [prereg: Header]: FALSIFIES (H1, H2, H3), REPRODUCES (check RP4; RP1 to RP3 were removed by Amendment A1), TOOL (a JOSS submission for `chaoslab`, release tag is the owner's decision), NEGATIVE allowed. An INCONCLUSIVE verdict counts as NEGATIVE for the value type [prereg: Decision conventions]. No claim of novelty is made [findings, head].

Sets per family [findings A]. R is regular, W weak or sticky chaotic, S strong chaotic, U unlabelled [prereg: Decision conventions]. W1 and W2 are the two disjoint parts of W by entry criterion [prereg: A1 item 2, A2 item 7].

| family | R | W | S | U | W1 | W2 |
|---|---|---|---|---|---|---|
| Y3 | 56 | 30 | 111 | 3 | 8 | 22 |
| Y4 | 55 | 47 | 457 | 4 | 16 | 31 |
| F3 | 77 | 12 | 104 | 7 | 8 | 4 |

A set with fewer than 20 orbits is not decidable [prereg: Decision conventions]. F3 has 12 W orbits, so every rule on W is not decidable there [findings A].

## Confirmatory results

| Claim | Verdict | Pointer |
|---|---|---|
| H1 | INCONCLUSIVE | [Decisions] |
| H2 | INCONCLUSIVE | [Decisions] |
| H3 | FALSIFIED (through H3c) | [Decisions] |
| H2c (reported apart) | SUPPORTED | [Decisions] |
| RP4 (reproduction check) | FAIL | [Decisions] |

Interval levels are 1 - 0.05/m_H, with m_H1 = 9, m_H2 = 11, m_H3 = 12 [findings B]. Fractions of orbits use exact intervals, the rest use the bootstrap [prereg: A1 item 1]. A sub-rule is SUPPORTED if every decidable family supports it and FALSIFIED if one falsifies it, with at least two decidable families except for the F3-only rules [prereg: A1 item 7].

Rule types [prereg: Decision conventions]. "Two thresholds (a, b)": SUPPORTED if value >= a and lower limit >= b; FALSIFIED if upper limit < b; else INCONCLUSIVE. "Single >= t": SUPPORTED if lower limit >= t; FALSIFIED if upper limit < t.

### H1: INCONCLUSIVE

**H1a and H1b: SUPPORTED.** Rule: fraction of R and C orbits with difference <= 1e-8, single >= 0.95, exact interval [prereg: A1 item 1]. H1a is the spread of the spectrum over the QR methods, H1b is L1 against L5 for lambda_1.

| family | statistic | value | interval | n | verdict (deciding bound) | pointer |
|---|---|---|---|---|---|---|
| Y3 | H1a and H1b | 1.0 | [0.9706, 1.0] | 197 | SUPPORTED (lower >= 0.95) | [T3] |
| Y4 | H1a and H1b | 1.0 | [0.9895, 1.0] | 559 | SUPPORTED (lower >= 0.95) | [T3] |
| F3 | H1a and H1b | 1.0 | [0.9700, 1.0] | 193 | SUPPORTED (lower >= 0.95) | [T3] |

Meaning: on the same stream, every tested orbit gives the same spectrum within the bound. The largest QR spread is 1.002e-10 and the largest L1 against L5 difference is 1.491e-12 [T3].

**H1c: INCONCLUSIVE.** Rule: Q_agr, median agreement time on W over that on S, two thresholds (10, 3) [prereg: A1 item 2].

| family | Q_agr | interval | n | verdict (deciding bound) | pointer |
|---|---|---|---|---|---|
| Y3 | 4.467 | [1.778, 112.1] | 141 | INCONCLUSIVE (value below 10, upper not below 3) | [findings B], [T4] |
| Y4 | 8.916 | [3.164, 39.83] | 504 | INCONCLUSIVE (value below 10, upper not below 3) | [findings B], [T4] |
| F3 | 0.9487 | [0.5012, 11.46] | 116 | NOT DECIDABLE (W = 12) | [findings B], [T4] |

Meaning: the data neither show nor exclude that weak orbits need much longer than strong ones for independent frames to agree.

### H2: INCONCLUSIVE

**H2a M_W: INCONCLUSIVE.** Rule: median relative spread R(n_H2) on W, two thresholds (0.10, 0.05) [findings B].

| family | M_W | interval | n | verdict (deciding bound) | pointer |
|---|---|---|---|---|---|
| Y3 | 0.1279 | [0.05074, 0.2029] | 30 | SUPPORTED (value >= 0.10, lower >= 0.05) | [T6] |
| Y4 | 0.02082 | [0.008275, 0.1004] | 47 | INCONCLUSIVE (value below 0.10, upper not below 0.05) | [T6] |
| F3 | 0.1579 | [0.08840, 1.107] | 12 | NOT DECIDABLE (W = 12) | [T6] |

Meaning: finite-time estimates on weak orbits differ a lot in Y3, but this is not established across families. The Y3 verdict depends on the bootstrap seed: the lower limit 0.05074 is just above 0.05, and an independent bootstrap with another random stream gives INCONCLUSIVE [findings B, C]. H2a M_W and H2 are INCONCLUSIVE either way, because of Y4 [findings B].

**H2a M_W / M_S: SUPPORTED.** Rule: two thresholds (3, 1.5) [findings B].

| family | ratio | interval | n | verdict (deciding bound) | pointer |
|---|---|---|---|---|---|
| Y3 | 4.842 | [1.726, 102.1] | 141 | SUPPORTED (value >= 3, lower >= 1.5) | [T6] |
| Y4 | 8.480 | [3.255, 41.65] | 504 | SUPPORTED (value >= 3, lower >= 1.5) | [T6] |
| F3 | 0.8715 | [0.4367, 6.209] | 116 | NOT DECIDABLE (W = 12) | [T6] |

Meaning: in the two map families the spread on weak orbits is clearly larger than on strong orbits.

**H2b (F3 only): INCONCLUSIVE.** Rule: SUPPORTED if the interval of d excludes 0 and its end nearer to 0 is at least 3 times the upper limit of E_eff; FALSIFIED if the interval of d contains 0 and lies inside +-0.05 m_ref [prereg: A1 item 3]. d is the integrator effect, d_0 a null contrast, E_eff the estimator effect.

| set | d [interval] | d_0 [interval] | E_eff (upper) | n | verdict (deciding bound) | pointer |
|---|---|---|---|---|---|---|
| S | -0.0003917 [-0.002962, 0.001967] | -3.921e-5 [-0.002415, 0.002325] | 7.458e-6 (2.767e-5) | 104 | INCONCLUSIVE (d contains 0; lower -0.002962 outside the band +-0.001694) | [findings B], [T7] |
| W | -0.005090 [-0.01145, 0.0002779] | -0.002724 [-0.007071, 0.002372] | 3.604e-6 (1.314e-4) | 12 | NOT DECIDABLE (W = 12) | [T7] |

Meaning: no integrator effect is detected on S, and the interval is too wide to exclude an effect of 5 percent of m_ref. On S, m_ref = 0.03388 [findings B]. Without a rule: Q_IE is 209.8 (S) and 1412 (W), the slopes of the integrator deviation against step all have intervals containing 0, and E_eff with the order 2 continuous QR is 0.006184 (S) [findings B], [T7].

### H2c: SUPPORTED (reported apart from H2)

Rules: slope of the continuous QR bias at order q, single >= q - 0.75; rho_int inside [0.5, 2]. Pooled F3 starts, T_c = 125 [prereg: A1 item 4].

| statistic | value | interval | n | rule | verdict (deciding bound) | pointer |
|---|---|---|---|---|---|---|
| slope, order 2 | 1.849 | [1.713, 1.940] | 200 | >= 1.25 | SUPPORTED (lower limit) | [T8] |
| slope, order 4 | 5.002 | [4.858, 5.164] | 200 | >= 3.25 | SUPPORTED (lower limit) | [T8] |
| rho_int | 0.9993 | [0.9989, 1.0001] | 200 | [0.5, 2] | SUPPORTED (interval inside band) | [T8] |

Meaning: the bias of the continuous QR falls with the step at least as fast as its order requires. This confirms a known property of the module. The horizon and the single threshold were set after test values were seen [prereg: A1 item 4]. At T = 1000 (reported) the slopes are 1.286 [1.200, 1.390] and 4.964 [4.809, 5.115] [T8].

### H3: FALSIFIED

H3 is falsified by H3c. H3a and H3b are INCONCLUSIVE [findings B].

**H3a: INCONCLUSIVE.** Rules at budget b_P = 1600 on W: U (share of orbits with unequal verdicts), two thresholds (0.20, 0.10); A_min (smallest pairwise agreement), SUPPORTED if upper limit <= 0.80, FALSIFIED if lower limit > 0.80 [findings B], [prereg: Decision conventions].

| family | statistic | value | interval | n | verdict (deciding bound) | pointer |
|---|---|---|---|---|---|---|
| Y3 | U | 0.1667 | [0.03083, 0.4312] | 30 | INCONCLUSIVE (value below 0.20, upper not below 0.10) | [T10] |
| Y4 | U | 0.4889 | [0.2775, 0.7031] | 45 | SUPPORTED (value >= 0.20, lower >= 0.10) | [T10] |
| F3 | U | 0.1 | [0.0002085, 0.5896] | 10 | NOT DECIDABLE (n = 10) | [T10] |
| Y3 | A_min | 0.8667 | [0.6667, 1.0] | 30 | INCONCLUSIVE (0.80 inside the interval) | [T10] |
| Y4 | A_min | 0.5778 | [0.3556, 0.7556] | 45 | SUPPORTED (upper <= 0.80) | [T10] |
| F3 | A_min | 0.9 | [0.6, 1.0] | 10 | NOT DECIDABLE (n = 10) | [T10] |

Meaning: indicators disagree on weak orbits in Y4, but this is not shown for Y3 and cannot be decided for F3.

The negative control (U on S) is 0.4 [0.2699, 0.5408], n = 110 (Y3); 0.08150 [0.04912, 0.1249], n = 454 (Y4); 0.5682 [0.4108, 0.7164], n = 88 (F3) [T10]. In Y3 and F3 the control fails: U on S is larger than U on W, so the disagreement at b_P is not specific to weak chaos there. On F3, b_P = 1600 steps is only 80 time units [findings B].

**H3b: INCONCLUSIVE.** Rule: Q, largest over smallest median detection time on S, two thresholds (10, 3) [prereg: A1 item 5].

| family | Q | interval | n | verdict (deciding bound) | pointer |
|---|---|---|---|---|---|
| Y3 | 5.013 | [2.239, 15.88] | 111 | INCONCLUSIVE (value below 10, upper not below 3) | [T10] |
| Y4 | 2.52 | [1.969, 3.16] | 457 | INCONCLUSIVE (upper 3.16 just not below 3) | [T10] |
| F3 | 3.162 | [2.239, 4.739] | 104 | INCONCLUSIVE (value below 10, upper not below 3) | [T10] |

Meaning: detection times differ between indicators, but by less than the factor that would support the claim. The GALI_4 median on S is censored in Y3 (66 of 111 orbits) and F3 (104 of 104) at N_c = 1600; a censored median does not enter the minimum of Q [findings B], [T11].

**H3c (N = 2 only): FALSIFIED.** Rule: fraction of regular orbits with all three slopes of GALI_2, 3, 4 within 0.5 of (0, -2, -4) over n in [100, 1000], single >= 0.80, exact interval [prereg: A1 item 6]. These are the published regular-orbit laws for this torus dimension [@Skokos2007; @SkokosManos2016].

| family | fraction | interval | n | verdict (deciding bound) | pointer |
|---|---|---|---|---|---|
| Y3 | 0.3036 | [0.1465, 0.5019] | 56 | FALSIFIED (upper < 0.80) | [findings B], [T12] |
| Y4 | 0.5556 | [0.3554, 0.7437] | 54 | FALSIFIED (upper < 0.80) | [findings B], [T12] |
| F3 | 0.02597 | [0.00086, 0.1273] | 77 | FALSIFIED (upper < 0.80) | [findings B], [T12] |

Meaning: in this window most or many regular orbits do not show the slope pattern, so the rule of this study fails in every family. The identified torus dimension is 2 for 17 of 56 (Y3), 30 of 55 (Y4) and 2 of 77 (F3) regular orbits; no dimension is assigned to 38, 24 and 70 orbits [findings B], [T12]. The study makes no statement on N >= 3 [prereg: A1 item 6].

### RP4: FAIL (reproduction check, enters no hypothesis)

| part | rule | passing | orbits | share | verdict (deciding value) | pointer |
|---|---|---|---|---|---|---|
| a | regular slopes in [-0.1, 0.1], [-2.3, -1.7], [-4.3, -3.7], share >= 0.8 | 12 | 93 | 0.1290 | FAIL (share < 0.8) | [T2] |
| b | decay rate within 30 percent of the gap sum, share >= 0.8 | 13 | 221 | 0.0588 | FAIL (share < 0.8) | [T2] |

Meaning: this study's test of the GALI laws, on its own orbits, windows and bands, does not pass. The source does not give its starts, so the check uses this study's orbits [prereg: Reproduction checks]. The FAIL alone is not evidence against the published laws: on the maps the median slopes are close to the law, while single orbits scatter outside the narrow bands, and part b compares a short-time rate with long-time exponents (exploratory) [findings D].

No chaotic orbit of these cells lacks a fit [T2]. The median exponents of y4-n2-w are 0.07049 and 0.01450, beside the 0.07 and 0.008 of the source [@SkokosManos2016], with no pass rule [T2].

## Reported without a rule

**Pairing.** The share of items above the diagnostics threshold for the symplectic pairing residual is 0.0 in every group [T5], [findings B].

**W1 against W2.** The two parts of W differ [findings B].

| family | Q_agr W1, W2 | M_W W1, W2 | M_W/M_S W1, W2 | U W1, W2 | pointer |
|---|---|---|---|---|---|
| Y3 | 0.0562, 6.352 | 0.001348, 0.1638 | 0.0511, 6.203 | 0.125, 0.1818 | [T4], [T6], [T10] |
| Y4 | 2.240, 35.50 | 0.004294, 0.08680 | 1.748, 35.34 | 0.7333, 0.3667 | [T4], [T6], [T10] |
| F3 | 0.8400, 10.80 | - | - | 0.0, 0.25 | [T4], [T10] |

Median agreement steps for W1 and W2 are 316 and 35717 (Y3), 1122 and 17783 (Y4) [findings B]. So the slow agreement in W comes mostly from W2 [findings B]. The old statistic Q_conv is 1.995 (Y3), 8.913 (Y4), 1.058 (F3) [findings B].

**H4 (descriptive, no verdict).** Minimum angle theta_min between the unstable and stable CLV spans [@Ginelli2007]. Of 963 `clv` orbits, 787 have angles, 175 are lost with a pilot error and 1 with an unstable set error [findings B], [T13].

| family, set | with angles / orbits | median | share below 1e-2 | cap bound | pointer |
|---|---|---|---|---|---|
| Y3 W | 22 / 30 | 0.004647 | 0.6753 | 22 | [findings B], [T13] |
| Y3 S | 95 / 111 | 0.03877 | 0.3889 | 54 | [findings B], [T13] |
| Y3 R | 42 / 56 | 0.0001703 | 0.9503 | 42 | [findings B], [T13] |
| Y4 W | 35 / 47 | 0.004048 | 0.6907 | 31 | [findings B], [T13] |
| Y4 S | 431 / 457 | 0.09664 | 0.07812 | 117 | [findings B], [T13] |
| Y4 R | 35 / 55 | 7.271e-5 | 0.9706 | 35 | [findings B], [T13] |
| F3 W | 8 / 12 | 0.003043 | 0.9916 | 8 | [findings B], [T13] |
| F3 S | 68 / 104 | 0.004494 | 0.7986 | 68 | [findings B], [T13] |
| F3 R | 42 / 77 | 0.003411 | 0.7738 | 42 | [findings B], [T13] |

"Cap bound" counts orbits where the transient cap of 20000 handoffs bound. It binds on every orbit with angles in the R sets, in Y3 W and in F3, on 31 of 35 in Y4 W, and on 171 of 526 in the S sets of the maps [findings B]. Those angles may not be converged. On the maps, R has smaller angles than S [findings B].

**Cost.** The continuous QR costs 0.393 (f3-e12) and 0.401 (f3-e8) of discrete RGS per step, recorded only [findings C], [T14].

## Exploratory (decides nothing)

This section is exploratory. It decides nothing, and its windows were chosen after the data were seen [findings D]. It changes neither H3c nor RP4. Script: `verify/p3-higher-dimensions-2-exploratory.jl`.

- **E1, slope window.** On F3 the share of regular orbits matching all three slopes is 0.026 over [100, 1000] steps and 0.818 over [10000, 100000] steps [findings D]. F3 has step 1/20, so [100, 1000] is only 5 to 50 time units, before the power law sets in [findings D]. On the maps the medians are close to the law, but single-orbit slopes over one decade scatter [findings D]. This is consistent with a window that is too early on F3.
- **E2, decay rates.** Fit ranges end after a median of 178 to 6310 steps, against N_1 = 1048576 [findings D]. Shares within 30 percent are higher with the finite-time spectrum than with the spectrum at N_1 (Y3, k = 2: 0.72 against 0.35) [findings D]. This is consistent with RP4b comparing a short-time rate with long-time exponents.
- **E3, seed sensitivity.** With 10000 replicates, as in the plan, 68 percent of 400 seeds give a lower limit of at least 0.05 for H2a M_W of Y3 [findings D].

What it does not show [findings D]:

- The maps stay below the 0.80 share in every window tried.
- The F3 share of 0.818 was found after looking. It is not a pass.
- With the local spectrum every share in E2 is still below 0.80, so the local spectrum does not remove the failure.

## What this means for the next study

Suggestions only; none is a result of this study.

- Set slope windows for flows in time units, not in steps [findings D, E1].
- Test RP4b against finite-time exponents [findings D, E2].
- Draw more W orbits, above all on F3 [findings A, C].
- Use a larger CLV transient [findings B, H4].

## Audit trail

- A second run of the analysis gave byte-identical files [findings C].
- The seed-independent parts were checked against two independent Python implementations (`verify/analysis-d136-oracle.py`, `verify/analysis-d136-rules.py`) on the real store: no mismatch in a value or a count. Of 38 verdict lines one differs, H2a M_W of Y3 [findings C].
- The first implementation predates Amendment A3; with the A3 rule in a scratch copy, every value of T13 agrees too [findings C].
- Preregistration and panel hashes were equal at start and end; the one session was clean [manifest: prereg, panel, sessions].
- No threshold was changed after the data of the study. Amendments A1 to A3 were made before the first chunk. A1 was written after test orbits were seen, disjoint from the panel [findings C].
- The numbers here were copied from the tables, findings, manifest and preregistration, not recomputed from the stored series.

## Limitations

- 20 `clv` chunks failed. H4 loses orbits, more of them in R and F3 [findings C].
- F3 has too few W orbits for any rule on W [findings C].
- H3c covers N = 2 only. The panel is one draw: two parameter pairs for Y3, two regimes per N for Y4, two energies for F3 [findings C].
- W has 30 orbits in Y3 and 47 in Y4, so the intervals of every rule on W are wide [findings C].
- H2a M_W of Y3 depends on the bootstrap seed [findings B, D].
- The negative control of H3a fails in Y3 and F3 [findings B].
- H2c confirms a known property under a rule set after test values were seen [prereg: A1 item 4].
- Many CLV angles are cap bound and may not be converged [findings B].
- The horizons of the parameter table are checked against the run block of the preregistration, because the manifest holds no run block [Deviations].
- A chunk hash is the plan hash of the manifest entry and a root attribute; the bytes of a chunk are not hashed against the manifest [Deviations].
- No overrides are recorded in the manifest [Deviations].
- The readings P143 to P150 used by the analysis are listed in the tables file [Readings].

## Uncited claims

- The thresholds of all rules are set by this study. No citation supports them.
- L3, L4, L4b and L5 (QR variants) and E_eff, Q_IE and rho_int are used as the preregistration defines them, without a citation.
- The maps of Y3 and Y4 and the Henon-Heiles system of F3 are not cited here.
- The reading of E1 to E3 rests on this study's data alone.
