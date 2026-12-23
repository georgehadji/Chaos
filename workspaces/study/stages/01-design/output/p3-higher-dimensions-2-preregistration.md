# Preregistration: p3-higher-dimensions-2

FROZEN 2026-12-22 (owner: "Freeze"). It replaces `p3-higher-dimensions-preregistration.md` (same folder), whose stage 03 run the owner stopped at 81 of 645 chunks (decision D133, `/_config/decision-log.md`); by the rule of that file a change after the first panel chunk is a new preregistration. The science is unchanged: hypotheses, thresholds, metrics, cells, arms and horizons are those of the replaced file with its Amendments A1 and A2 folded in. What differs is listed in "Changes from the replaced preregistration". The points Q1 to Q7 in "Open points for the owner" were decided on 2026-12-22. Values marked "(proposal)" were accepted by the owner on 2026-12-07 and are in force; the labels P1 to P33 are the decisions recorded in the replaced file, section "Open points for the owner".

## Header

| Field | Value |
|-------|-------|
| Study slug | p3-higher-dimensions-2 |
| Paper | P3 of the paper sequence in `/_config/research-question.md`; research line R3 (scalable LE / CLV / indicator computation) |
| Claims tested | H1 tests claim C1 (asymptotic equivalence) for the full spectrum in dimensions 4 to 20 and for flows. H2 tests claim C2 (finite-time inequivalence) plus integrator effects on F3 and the own-discretization bias of the continuous QR. H3 tests claim C3 (diagnostic inequivalence) for GALI_k, MEGNO, FLI, OFLI, and the published GALI laws. H4 (CLVs) is descriptive and has no decision rule |
| Value types | FALSIFIES (H1, H2, H3: each has a metric and a numeric decision rule fixed before any data exists), REPRODUCES (rows of `/_config/bibliography/benchmarks.md`, checks RP1 to RP4 in "Hypotheses"), TOOL (a JOSS submission for `chaoslab`; the study uses only `verified` modules; the release tag is the owner's decision), NEGATIVE allowed (an unsupported hypothesis is reported with the same tables). NOT claimed: NOVEL (no prior-art check yet; risk K9; the prior art to check is in Open points P16) |
| Git SHA at freeze | 23e29d0953fa3ae47dfedf0861037c9c2a5fe359 (parent commit of the freeze commit) |
| SHA-256 of this file | 70780e49ec4384a2b7858f3d74db972a92776b0b4abead1ee4aeced16e66e29e (rule as p2: the whole cell is replaced by the word SELF before hashing, UTF-8, LF) |
| Amendment log | A1 (2026-12-22, decision rules H1a to H1c, H2b, H2c, H3b, H3c, arms and cells; parent commit ae03b864a2f7d8758297ef330597fa4c275cfdf7; replaces hash 3df510ba5a9c471cfe585c1b2055eb35334cf864a7c605c90d738a0ff9e462df; section "Amendment A1"); A2 (2026-12-22, dry run of A1 item 11, readings of the rules; parent commit a51a3688088ea739b3fab59ff8e8b082542541df; replaces hash 553dbf236611ba69af1a20c80732af3c360ae015c913abd9fb98e9cab5c574c2; section "Amendment A2"); A3 (2026-12-23, orbits kept for H4, one reading of H2b; parent commit e12d1c8b36ba18804187d2c50f74e2efbbba9921; replaces hash 72e00bda916383ad69a08d5e28c49031a706e550fbd76f3dbcf9b29410e1277f; section "Amendment A3") |

Value types, in the words of `/_config/value-types.md`:
- FALSIFIES: H1 to H3 each have a metric and a numeric decision rule below; the pilot may change only the keys listed in "Pilot calibration" and only by an amendment before panel data exist.
- REPRODUCES: independent confirmation of a published value, matching a `benchmarks.md` row within a stated tolerance. Only what those rows say is quoted; where a tolerance is not in the row it is this study's proposal and says so.
- TOOL: verified, reusable code other researchers can run. The run uses only catalog rows with `Status` = `verified` (Methods, scope check).
- NEGATIVE: a hypothesis that is not supported is reported with the same figures and tables as a supported one.

## Changes from the replaced preregistration

1. Code. The run uses the module `experiments` with Amendment D133: for d > 2 the determinant threshold is `det_residual_tol eps N^2 (1 + M)^2`, and the orthogonality threshold of L3 (CGS) with k >= 3 columns uses G_w^2. The multipliers of `numerics-defaults.toml` are unchanged. The rule has its home in `experiments-spec.md`, "Amendment D133".
2. Panel. The accepted panel `p3-higher-dimensions-panel.toml` (1287 orbits and 4 controls, decision D132) is reused without a rebuild, as p2 reused the p1 panel. The panel block below is the block it was built from, unchanged, and `panel_prereg_sha256_accepted` names the version it was built under (Q1).
3. Store. All 645 chunks are computed again under the new slug. No chunk of the stopped run is used: the item hashes include the code version (Q2).
4. CLV arms. A chunk of a `clv` arm that fails does not count towards the 5 percent stop rule, and one orbit with a `pilot` error does not remove the other orbits of its chunk from H4 ("Stopping rules"; Q3).
5. Pilot. The calibration values of Amendment A2 are kept. The pilot is repeated with the D133 code as a health check before the freeze and changes no value ("Pilot calibration"; Q4).
6. Guard of the continuous QR. The estimator `cqr2_h10` (order 2, only in the arm `hcqr_10`, step 1/10) has the guard 5e-2; every other continuous QR run keeps 1e-2 ("Arms"; Q7).

What was seen before this file. The stopped run closed 81 chunks of the arms `est1_m` and `est2_l1_m` (methods L1, L3, L4). Their health records (determinant and orthogonality residuals, thresholds, flags, costs) were read to find the cause of the failures, and the 404 items of the 12 failed chunks were run again at full length to verify D133. No hypothesis statistic, reference label or set R, W, S was computed, and no threshold of H1 to H3 was changed. The integration and the seeds are the same, so the exponents of those chunks are expected to come out the same.

## Decision conventions

Used by every rule below.

- Orbit sets. R (regular), W (weak or sticky chaotic) and S (strong chaotic) are defined in "Panel" from reference labels. A set with fewer than 20 orbits (min_set, proposal) is "not decidable": reported with its count, neither pass nor fail. A decision that needs a family (Y3, Y4, F3) is taken per family; a hypothesis rule is the intersection over the decidable families (a hypothesis is SUPPORTED only if every decidable family supports it). At least two of the three families must be decidable for a SUPPORTED or FALSIFIED verdict; otherwise the verdict is INCONCLUSIVE (proposal).
- Intervals. Percentile bootstrap, orbits resampled with replacement within the set, 10^4 resamples (proposal, the p1 and p2 convention), seed 20261012 (`numerics-defaults.toml`). The interval level is 1 - 0.05 / m_H with m_H the number of statistics decided in hypothesis H (Bonferroni): m_H1 = 9, m_H2 = 11, m_H3 = 12 (proposal; recounted from the cells after the N = 2 to 10 extension, unchanged because the new cells join the family Y4 and the number of families stays 3: P10, P32). No p-value is used anywhere.
- Rule types, for a statistic with point value s and interval [lo, hi]:
  - single threshold t (">= t"): SUPPORTED if lo >= t; FALSIFIED if hi < t; otherwise INCONCLUSIVE.
  - two thresholds (t_p, t_l): SUPPORTED if s >= t_p and lo >= t_l; FALSIFIED if hi < t_l; otherwise INCONCLUSIVE.
  - upper bound ("<= t"): SUPPORTED if hi <= t; FALSIFIED if lo > t; otherwise INCONCLUSIVE.
  - band [a, b]: SUPPORTED if [lo, hi] lies inside [a, b]; FALSIFIED if it is disjoint from [a, b]; otherwise INCONCLUSIVE.
- A hypothesis with several sub-rules is SUPPORTED if all are SUPPORTED, FALSIFIED if any is FALSIFIED, otherwise INCONCLUSIVE. INCONCLUSIVE is reported as such and counts as NEGATIVE for the value type.

## Hypotheses

Notation, sets and metric definitions are in "Panel" and "Metrics". "Same stream" means the same orbit, the same renormalization interval (tau = 1 handoff per step, `renorm_interval_tau`) and the same seeded initial frame. N_1 = 2^20 = 1048576 steps is the reference horizon of maps and of flows at step 1/20 (T_1 = 52428.8 time units) (proposal).

### H1 (claim C1 in higher dimensions)

Statement: discrete QR variants (CGS L3, MGS L4, RGS L4b, Householder L5), Benettin (L1) for lambda_1, and, for flows, the continuous QR (L8), agree on the full spectrum after a regime-dependent convergence time; the symplectic pairing residual eps_pair is reported.

- H1a [Replaced by Amendment A1, item 1.] (same stream, full spectrum). Metric Delta_QR = max over i of (max minus min over {L3, L4, L4b, L5} of lambda_i(N_1)), arm `est1`. An orbit passes if Delta_QR <= 1e-8 (proposal, the p1 H1a value). Statistic: the fraction f_a of eligible orbits that pass. Rule: single threshold f_a >= 0.98 (proposal, the p1 value), per family. Eligible: rho in {R, C} and no failed chunk.
- H1b [Replaced by Amendment A1, item 1.] (Benettin against QR). Metric |lambda_1^L1(N_1) - lambda_1^L5(N_1)| on `est1`. Pass if <= 1e-8 (proposal). Statistic and rule as H1a.
- H1c [Replaced by Amendment A1, item 2.] (regime-dependent convergence time of the spectrum, independent frames). Arm `est2` (each of L1 for lambda_1, L3, L4, L4b, L5 has its own seeded frame). For an orbit with rho = C: n_conv = the smallest recorded n such that for every recorded k >= n, every member m and every index i it has: |lambda_i^m(k) - lambda_i,ref| <= 0.05 * max(|lambda_i,ref|, 0.1 lambda_1,ref) (both numbers proposal), with lambda_ref the L5 value of `est1` at N_1. An orbit that never enters the band by N_1 gets n_conv = N_1 and is counted. Statistic: Q_conv = median over W of n_conv divided by median over S of n_conv. Rule: two thresholds (10, 3) (proposal; one decade, the p1 H3 convention, and the "regime-dependent" headline of `research-question.md`), per family that has both W and S decidable.
- Reported without a decision rule: eps_pair(n) for every spectrum run (`Diagnostics.eps_pair`, the maximum over i of |lambda_i + lambda_{d+1-i}|, estimator order), its value at N_1 and its running maximum, by estimator and class, and the share of items above the pair threshold in force, `pairing_const / (n_1 tau h) + R_sum` (D126 item 1, D127 item 1; `pairing_const` of `numerics-defaults.toml` unchanged, P22). The continuous QR against the discrete spectrum is H2c.
- Control gate (as p1): the exact-exponent controls of "Panel" must satisfy max over i of |lambda_i(N_1) - lambda_exact,i| <= `control_bound` = 1e-4 (proposal; run block, health) for every discrete method; a violation is a defect report that blocks the analysis, not a result. The code of the control check (`control_reasons`, `run_health.jl`) compares the largest error with `control_bound` alone; at N_1 the D126 item 2 tolerance `control_const / (N tau h)` is 5.3e-5, below 1e-4 (P21). The 1e-8 of H1a and H1b compares methods on one frame, not against an exact value, and is unchanged.

### H2 (claim C2 plus integrator effects)

Statement: finite-time spectra disagree most in weak chaos and sticky orbits; on F3 the integrator order and step change the estimates more than the choice of estimator; the continuous QR's own-discretization bias (continuous-qr stage 04, main finding) is tested here.

- H2a (finite-time disagreement by regime). Arm `est2`. R(n) = max over i of (max minus min over the members of lambda_i(n)) divided by lambda_1,ref. n_H2 = 1e4 steps for maps and T_H2 = 500 time units (1e4 steps) for flows (proposal, the p1 n_H2). Statistics: M_W = median over W of R(n_H2), and the ratio M_W / M_S. Rules: M_W two thresholds (0.10, 0.05) (proposal, the p1 values); M_W / M_S two thresholds (3, 1.5) (proposal). Both must be SUPPORTED. R on the regular set is reported as an absolute spread (lambda_ref is near zero), without a rule.
- H2b [Replaced by Amendment A1, item 3.] (integrator effect against estimator effect, F3 only). Integrator arms: S2 `Leapfrog`, S8 `PEFRL`, S12 `KahanLi` (order 8) at steps 1/10, 1/20, 1/40 (9 arms, proposal), reference arm KahanLi order 8 at 1/40; each with L5 on the same start set, horizon T_f = 1e4 time units (proposal). Estimator arms on the KahanLi8 orbit at step 1/20: L1, L3, L4, L4b, L5 and L8 at orders 2 and 4. Chaotic orbits of different integrators separate after a few Lyapunov times, so the comparison is on set means (not orbit by orbit): m_a(A) = mean over A of lambda_1^a(T_f); I_eff(A) = max over integrator arms other than the reference of |m_a(A) - m_ref(A)|; E_eff(A) = max over estimator arms other than L5 of |mean over A of (lambda_1^e - lambda_1^L5)| (paired, same orbit); the continuous QR enters E_eff with its order 4 only, order 2 is reported (proposal). Statistic: Q_IE(A) = I_eff(A) / E_eff(A) for A in {W, S} of F3. Rule: two thresholds (3, 1) (proposal). Also reported: Q with E_eff restricted to the discrete estimators (round-off level, so trivially large: stated so), and the slope of ln |m_a - m_ref| against ln(step) per method against its order (2 for S2, 4 for S8, 8 for S12), no rule.
- H2c [Replaced by Amendment A1, item 4.] (own-discretization bias of the continuous QR, F3). Orbits: all F3 starts of the panel on a KahanLi8 grid at steps 1/10, 1/20, 1/40, horizon T_c = 1000 time units (proposal; the bias was 5.4e-4 at t = 60 and 0.095 at t = 1000 for h = 1/20, continuous-qr verification, criteria 20 and main finding). b_q(h) = max over i of |lambda_i^CQR,q(T_c) - lambda_i^L5(T_c)| on the same orbit grid, q in {2, 4}. Statistics: the log-log slope of the set median of b_q(h) over the three steps, for q = 2 and q = 4; and the ratio rho_int = median b_4 on a PEFRL orbit at step 1/20 divided by median b_4 on the KahanLi8 orbit at step 1/20 (set level, same starts; the discrete spectrum of the same orbit is the baseline, so the orbit error cancels). Rules: slope bands [q - 0.75, q + 0.75] (proposal; the verification measured 1.99 and 4.36 on orbit C); rho_int band [0.5, 2] (proposal). Decided on the pooled F3 set R, W and S together, reported by set.
- Combination. H2 is SUPPORTED if H2a and H2b are SUPPORTED, FALSIFIED if either is FALSIFIED, otherwise INCONCLUSIVE. H2c is decided and reported separately: it tests a property of the module, not claim C2.

### H3 (claim C3 in higher dimensions)

Indicator set I_X: GALI_2 (= SALI), GALI_3, GALI_4, MEGNO, FLI on every system; OFLI on F3 only (maps have no vector field, catalog I6). Verdict rules per indicator are in "Metrics", table V1. Budget lists and the primary budget b_P are in "Metrics" M1.

- H3a (classification divergence at a fixed budget). On W at b_P: U(b_P), the share of orbits whose verdicts over I_X are not all equal, and A_min(b_P), the smallest pairwise agreement. Rules: U two thresholds (0.20, 0.10) (proposal, the p2 H1 values), A_min upper bound <= 0.80 (proposal). U on S at b_P is reported as a negative control.
- H3b [Replaced by Amendment A1, item 5.] (detection-time divergence). On S: M_X = median over S of the censored detection time t~_det(X) (M4), Q = max_X M_X / min_X M_X. Rule: two thresholds (10, 3) (proposal, the p2 H2 values).
- H3c [Replaced by Amendment A1, item 6.] (GALI_k and the regular-torus dimension; the published laws). On R, for each orbit the least-squares slopes s_k of ln GALI_k against ln n, k = 2, 3, 4, over the recorded n in [100, 1000] (proposal; GALI_4 on a 2-torus reaches the Float64 floor near n = 2.7e3, so the window ends below it, gali verification, criterion 12). Predicted slope pattern for a generic N-torus (N the number of degrees of freedom) from Skokos2007 and SkokosManos2016 (benchmarks.md, rows "GALI_k, regular orbit on N-dim torus" and "GALI_k, symplectic maps"): 0 for k <= N and -2 (k - N) for N < k <= 2N, generic deviation vectors. An orbit passes if all three slopes are within 0.5 (proposal; the gali verification used bands of 0.3) of the pattern of its system's N (Y3: N = 2; Y4: N = 2 to 10; F3: N = 2). No GALI order above 4 is computed (P9): for N >= 4 the predicted pattern of the three slopes is all zero, so for N >= 4 a pass shows only a torus dimension of at least 4, not which one. Statistic: the fraction passing. Rule: single threshold >= 0.80 (proposal), per family. Orbits that fit the pattern of a smaller torus dimension s < N are reported as such (the identification part of the claim), not counted as passes.
- Combination. H3 is SUPPORTED if H3a, H3b and H3c are SUPPORTED, FALSIFIED if any is FALSIFIED, otherwise INCONCLUSIVE. H3c alone carries the "GALI_k identifies the torus dimension" claim and is reported on its own line.

### H4 (CLVs, descriptive; no decision rule)

H4 is descriptive, not a test. For the chaotic and weak or sticky sets (W, S) and for R, per system and cell: the distribution of the minimum principal angle theta_min between the span of the unstable CLVs and the span of the stable CLVs (definition in "Metrics" M9): the 1, 10, 50, 90 percent quantiles, the shares below 1e-2 and below 1e-3, and the log-log slope of the empirical distribution function between 1e-4 and 1e-1 (the clv-ginelli verification, R2, recorded these for the standard map, Y3 and F3: median 0.82, 0.47, 0.68, shares below 1e-2 of 0.005, 0.010, 0.020). Nothing is accepted or rejected on these numbers. Differences between classes and systems are described with the quantiles only.

### Reproduction checks (REPRODUCES; each is pass or fail, none enters H1 to H3)

All on Y3 with (nu, kappa, mu) = (0.5, 0.1, 1e-3) in the lifted state (x1, x2, p1, p2), deviation vectors (1,1,1,1) and (1,0,0,0) in the labelling of Skokos2003a Eq. (9) (coupled-maps spec, item 3): orbit C = (0.5, 0.5, 0, 0) and orbit D = (3, 0.5, 0, 0) in the module labelling (positions first). Tolerances are the ones of the coupled-maps and gali stage 04 criteria; the benchmark rows themselves print only the reference values.

- RP1 [Replaced by Amendment A1, item 8.] (SALI of C, Skokos2003a; row "SALI, 4D Froeschle map, orbits C and D"): reference "fluctuates around 0.28". Pass if the time average of SALI over n in [1e4, 1e5] lies in [0.1, 0.5] (proposal; the coupled-maps criterion 20a gave 0.295).
- RP2 [Replaced by Amendment A1, item 8.] (SALI of D): reference 1e-16 after about 4.7e3 iterations. Pass if SALI first falls below 1e-12 at an n in [1e3, 2e4] (proposal; criterion 20b gave 3947).
- RP3 [Replaced by Amendment A1, item 8.] (maximal exponent, Skokos2010, rows "Maximal Lyapunov exponent, 4D Froeschle map"): reference about 8e-3 for D at 1e6 (the 5e-2 printed in the Skokos2003a text looks like a misprint, benchmarks.md). Pass if lambda_1(1e6) of D lies in [5e-3, 1.5e-2] (proposal; criterion 20c gave 0.0087), and lambda_1(1e6) of C is <= 1e-4 (proposal; criterion 20d gave 1.07e-5).
- RP4 (GALI_k laws, SkokosManos2016, row "GALI_k, symplectic maps"): the row gives a 4D map (Y4 with N = 2, K = 0.5, beta = 0.05, so eps = 2 beta = 0.1) with a chaotic orbit of lambda_1 = 0.07, lambda_2 = 0.008 and a regular orbit with GALI_2 constant, GALI_3 about n^-2, GALI_4 about n^-4. The row does not give the starts, so the check is on this study's orbits of cell Y4-N2-w and Y3 regular orbits: pass if (a) the regular slopes of H3c fall in the bands [-0.1, 0.1], [-2.3, -1.7], [-4.3, -3.7] (proposal; the gali criterion 12b bands) for at least 80 percent (proposal) of the regular orbits of Y3 and Y4-N2-w, and (b) for chaotic orbits of Y3 and Y4-N2-w the decay rate of ln GALI_k against n, fitted where GALI_k lies between 1e-3 and 1e-12 of its start, is within 30 percent (proposal) of the sum of gaps predicted from the same orbit's measured spectrum (lambda_1 - lambda_2 for k = 2, adding lambda_1 - lambda_3, lambda_1 - lambda_4). The measured lambda_1, lambda_2 of the cell are reported beside 0.07 and 0.008 without a pass rule.
- The Geist1990 rows (CQR 40 times the discrete cost; Table II exponents) are not reproduction targets here: the continuous-qr report measured 0.36 of the discrete RGS time on F3 (R1, risk K5) and no F3 system matches the damped driven Toda chain. The cost ratio is reported as a recorded line only.

## Panel

Three system families, 22 cells. All starts are drawn by seeded rules; membership in a class is fixed by numeric rules applied to screening runs and to the reference arm, never by looking at an indicator under test.

### Systems and cells (all proposals except the sources)

| Family | Cell | System and parameters | Source of the parameters |
|--------|------|-----------------------|--------------------------|
| Y3 (d = 4) | Y3-a | `FroeschleMap(0.5, 0.1, 1e-3)` | Skokos2003a (benchmarks rows SALI orbits C, D) |
| Y3 | Y3-b | `FroeschleMap(2.0, 0.5, 0.1)` | the second parameter set of the coupled-maps verification; not a literature value |
| Y4 (d = 2N) | Y4-N{2,...,10}-w | `StandardMapChain(N, 0.5, 0.1; boundary = :open)` | K = 0.5, eps = 2 beta = 0.1: SkokosManos2016 Eq. (30) (N = 2); extended to N = 3 to 5 as derived in coupled-maps spec D103 and to N = 6 to 10 by the same pattern (owner decision, P3) |
| Y4 | Y4-N{2,...,10}-s | `StandardMapChain(N, 3.0, 0.2; boundary = :open)` | the (K, eps) pair of the coupled-maps and clv-ginelli verifications (eps = 2 beta, beta = 0.1) |
| F3 (d = 4) | F3-E8, F3-E12 | `HenonHeilesFlow()` at E = 1/8 and E = 1/12, starts on the section q1 = 0, p1 > 0 | E values from the approved scope; chaotic fractions 0.5455 and 0.0057 on the 100 x 100 portraits (henon-heiles verification, criterion 11) |

- Maps use the wrapped types (`WrappedFroeschleMap`, `WrappedStandardMapChain`, counts exact) for every run, as p2 (decision D28 and `numerics-policy.md`). Lifted-against-wrapped sensitivity is not run (Known limits).
- Flows run as `IntegratorMap` of the Systems flow with the integrator of the arm; the reference integrator of every arm not named in H2b is S12 `KahanLi` order 8 at step 1/20 (order 8 energy error 1.4e-14 at 1/20, henon-heiles verification, criterion 6). One step is the handoff (tau = 1). Time T = steps / 20.
- N runs from 2 to 10 (P3): d = 2N is at most 20. The integrator frame limit of risk K22 (n <= 25 degrees of freedom) concerns the integrators of flows; F3 has n = 2, and even d = 20 or N = 10 is below 25.
- Y3-a is mostly regular with thin chaotic layers (orbit D has lambda_1 = 0.0087), Y3-b and Y4-s are strongly coupled, F3-E12 has almost no chaos. The classes of a cell that cannot be filled are recorded "short" and never filled from another class.

### Orbit classes: rules fixed before any data (proposals)

Quantities, for a start x: lambda_1(t) is the Benettin finite-time exponent (L1) with a seeded random unit vector; t = steps for maps and steps / 20 for flows; g(t) = t lambda_1(t); r(t) = g(t) / g(t / 10), with the value of g at the recorded grid point nearest t / 10 (20 points per decade). Floor phi(t) = max(1e-4, 3 ln t / t) (proposal: the regular finite-time law lambda_1 = O(ln t / t), Skokos2010 row of benchmarks.md, with the 1e-4 of the p2 LE rule).

- Screening: per cell N_start uniform starts on the torus [0, 2 pi)^d for maps (positions and momenta; the wrapped state), or `random_energy_start(E)` for F3, with stream label in "Seeds". N_start = 4096 per cell, 16384 for F3-E12 (proposal: the chaotic fraction there is 0.0057). Horizon t_scr = 1e5 steps (maps), 5000 time units (F3, also 1e5 steps), L1, Float64.
- Regular candidate: r(t_scr) <= 3 and lambda_1(t_scr) < phi(t_scr) (proposal; regular r is about 1.2 to 3).
- Chaotic candidate: r(t_scr) >= 5 and lambda_1(t_scr) >= phi(t_scr) (proposal, the p2 LE rule).
- Neither: ambiguous, excluded and counted per cell.
- Weak or sticky candidate (T): a chaotic candidate with r(t_scr) >= 50 (the exponent at t_scr / 10 is at most 0.2 of the exponent at t_scr, the p2 R4 stuck criterion in these variables; proposal) or with lambda_1(t_scr) <= 0.25 Lambda_90 (proposal), Lambda_90 being the 0.9 quantile of lambda_1(t_scr) over the chaotic candidates of the same cell. Strong candidate (C): a chaotic candidate that is not in T. No island-boundary geometry is used: the standard-map spec holds none, and a geometric definition would need new literature (as p2, R4).
- Draw: per cell and class (R, T, C) n_cls = 40 orbits (proposal), without replacement from the qualifying candidates, stream per cell and class. Upper bound 22 cells x 3 x 40 = 2640 orbits (2400 maps, 240 flows). A short class keeps what exists.
- Reference labels rho (the sets used in every hypothesis): from the L5 series of `est1` at N_1 with the same rule (R if r(N_1) <= 3 and lambda_1(N_1) < phi(N_1); C if r(N_1) >= 5 and lambda_1(N_1) >= phi(N_1); U otherwise, excluded and counted). Sets: R = rho R. W = rho C and (lambda_1(t_scr) / lambda_ref <= 0.2 or lambda_ref <= 0.25 Lambda_90 of the cell), with lambda_ref = lambda_1(N_1) (the p2 R4 and W2 definitions, restated). S = rho C and not W. The confusion table of design class against rho is reported.
- Duplicates and mirror pairs: none removed; orbits are treated as independent in the bootstrap (as p3-abstention). Maps with reflection symmetry can give mirror orbits; the screening draw is uniform so a mirror coincidence has probability near zero and is not excluded.
- Exact-exponent controls (not in any set): the Y5 hyperbolic `LinearSymplecticMap` at d = 4, d = 10 and d = 20 (exact exponents ln |eigenvalue|), and Y4 with eps = 0 at N = 3 (N copies of Y1, bitwise; the origin spectrum of the chain Laplacian is exact, catalog Y4). Parameters (proposal): Y5 at d = 4 with mu = (3, 2), at d = 10 with mu = (3, 2, 3/2, 5/4, 6/5), at d = 20 with mu = (3, 2, 3/2, 5/4, 6/5, 7/6, 8/7, 9/8, 10/9, 11/10) (the d = 20 values are this study's invention: the d = 10 list continued by (k + 1)/k after 6/5); Y4 N = 3, K = 3, open ends (P20); the exact exponents follow from the texts (module E54). They run `est1` only (arm `controls`).
- Double64 check subset D: 10 percent (proposal) of the orbits of each cell and class, drawn by a seeded stream from design classes only (never from labels), at least 2 per nonempty class.

## Methods

### Scope check against the catalogs

Every row the study uses has `Status` = `verified` (read in `/_config/catalogs/` on 2026-11-19). Qualifiers matter and are listed.

| Row | Method or system | `Status` | Use here |
|-----|------------------|----------|----------|
| Y3 | coupled standard maps / Froeschle 4D map | verified | family Y3 |
| Y4 | N coupled standard maps (2 <= N <= 100) | verified | family Y4, N = 2 to 10 |
| F3 | Henon-Heiles | verified (GPU part of criterion 16 not run; portrait at 200 x 200, the paper's 500 x 500 not run) | family F3 |
| Y5 | linear symplectic maps | verified | controls |
| L1 | Benettin | verified | `est1`, `est2`, screening |
| L3, L4, L4b, L5 | CGS, MGS, RGS, Householder | verified | `est1`, `est2` |
| L8 | continuous QR | verified (CPU only) | F3 only |
| L12 | Ginelli CLVs | verified (CPU only) | H4 |
| I1 | finite-time lambda_1(n) | verified | reference rule |
| I2 | SALI (= GALI_2) | verified | `ind2`, `ind2f` |
| I3 | GALI_k | verified | `ind4` |
| I5 | FLI | verified | `ind2`, `ind2f` |
| I6 | OFLI | verified (GPU part of criterion 18 not run) | `ind2f`, F3 only |
| I8 | MEGNO | verified | `ind2`, `ind2f` |
| S2, S8, S12 | `Leapfrog`, `PEFRL`, `KahanLi` | verified (GPU runs of criterion 18 not run) | F3 integrator arms |
| R1 | Taylor reference | verified | not run in the study arms (used by module verification); listed for the oracle role only |

Excluded because not verified or verified only in part: L9 (verified for d = 2 only), L12b (planned), I4 (planned), I7 (planned), S10 (planned), S13 not used (verified but not needed), RLI, stretching numbers, NAFF/FMA, weighted Birkhoff (not in the approved scope).

### Arms (proposal)

All Float64, renormalization interval tau = 1, seeded random orthonormal frames, health multipliers `orthogonality_tol`, `pairing_residual_tol`, `det_residual_tol` of `numerics-defaults.toml` unchanged, in the threshold forms of D133. Series are recorded on a grid of 20 points per decade, as p2. The API names are those of `src/Lyapunov`, `src/Indicators`, `src/Integrators` and `src/Tangent`. The arms below are run in the grammar of the module as the 37 arms of the run block ("Machine-readable blocks", item 3), which splits an arm by maps and flows, by estimator frame and by integrator step.

| Arm | Members and frames | Horizon | Systems |
|-----|--------------------|---------|---------|
| `scr` | `Benettin()`, one random vector | t_scr = 1e5 steps | all cells |
| `est1` | `Benettin()` (first column of frame a), `QRSpectrum(CGS())`, `QRSpectrum(MGS())`, `QRSpectrum(RGS())`, `QRSpectrum(HouseholderQR())` (Householder, runner id L5; `LapackQR` is the runner's L6), all frame a, k = d | N_1 | all |
| `est2` | the same five, each with its own seeded frame (a to e) | N_1 | all |
| `cqr` | `ContinuousQR(map, flow; order = 2)` and `order = 4`, frame f, on the `est1` orbit grid | N_1 | F3 |
| `ind2` | chain `FLI(replace = false)`, `MEGNO(replace = false)`, `SALI()`, k = 2 (one replacer, placed last) | N_c = 204800 steps | maps |
| `ind2f` | chain `OFLI(flow; replace = false)`, `FLI(replace = false)`, `MEGNO(replace = false)`, `SALI()`, k = 2 | N_c = 10240 time units (204800 steps) | F3 |
| `ind4` | `GALI()` with K = 4 columns, yielding GALI_2, GALI_3, GALI_4 | N_c | all |
| `dsub` | `est1` members L1 and L5 in Double64 on the subset D | N_c | all |
| `hint` | L5 with the integrators of H2b | T_f = 1e4 time units | F3 |
| `hcqr` | L5 and `ContinuousQR` orders 2 and 4 at steps 1/10, 1/20, 1/40 on a KahanLi8 orbit | T_c = 1000 time units | F3 |
| `clv` | `ClvGinelli(map; tau, orthonormalizer = RGS(), storage = :store)`, `propagate_clv`; angles of the unstable and stable sets | window 1e5 steps after transients | all |

- Frames: random orthonormal, seeded, recorded per item. For `ind4` the four columns are the first four columns of a random orthonormal frame; `check_frame` runs before the first chunk (Indicators, D67). A frame with a column parallel to the vector field is refused for OFLI.
- MEGNO is read in the (2, 0) form `Ybar20` on every system (p2, decision D73), regular level 1/2. This is a choice for flows (Open points P11).
- Chains follow the one-replacer rule of the Indicators layer (D71, D72). Mixed column counts are avoided by running `ind2` (k = 2) and `ind4` (k = 4) as two arms.
- Continuous QR: step 2h with orbit grid h, the module guard `E_max` = 1e-2 (code value; the spec text still says 1e-3, continuous-qr review L6), except 5e-2 for order 2 at step 1/10 (`cqr2_h10`). Reason: on the 72 F3 starts of the health pilot the largest frame defect E of order 2 is at most 0.0293 at step 1/10 (all 72 above 1e-2, the first time by step 88), 0.0068 at 1/20 and 0.0016 at 1/40 over 1000 time units, a factor of about 4 per halving, and it stays at 0.0068 over 2^20 steps at 1/20. It is the discretization error that H2c measures, not a defect, and with the guard 1e-2 H2c would have two steps left for its order 2 slope. The value 5e-2 was chosen after these pilot defects were seen; no exponent was read. H2c reports the largest E per step and order beside the slope.
- CLV transients: n_f = n_b = 2 n*, n* = 120 / (g_min Dt) (clv-ginelli Amendment D124) from a pilot of 1000 handoffs (`clv_pilot`, `clv_nstar`), capped at 20000 handoffs (proposal); in the module (E60) `pilot_handoffs` = 1000, and a pilot with a non-positive gap fails that orbit with a health error of kind `pilot` and is not lengthened automatically (P28). Reasons: the clv-ginelli verification showed a 300-handoff pilot gives a negative n* on a sticky F3 start (ArgumentError) and the 40 of the plan is met within noise on 12 of 13 cases but the spec's 25 is exceeded by up to 1.6 (R4).
- Precision: Float64 for all arms; Double64 on `dsub` (`bigfloat_bits` unused). Defaults of `numerics-defaults.toml` used unchanged: `seed`, `renorm_interval_tau`, `orthogonality_tol`, `pairing_residual_tol`, `det_residual_tol`, and the D126 keys `pairing_const` (37) and `control_const` (56), which the run block cannot override. Overrides: `backend` below, `precision` per arm. No key of the file is filled by this study.

### Compute and backend

CPU only (23 cores, `environment.md`; owner decision P13): backend `cpu` for both precisions, no GPU arm, no BigFloat arm. The pending re-check of risk K23 (`verify/gpu.jl`, decision D115) is outside this study: every item is of a D125 kind and runs on the CPU. The continuous QR and the CLV have no device kernel; Double64 does not compile for the device (K20). The budget below is for the CPU.

## Metrics

Exact definitions; scores are read from the stored series and tables, nothing is recomputed from orbits except where stated.

- M0 Spectrum. lambda_i(n), i = 1 to d, from the log R_ii sums of the QR members at the grid step n, per unit step for maps and per unit time for flows (Foundation compensated sums). lambda_ref,i = the L5 value of `est1` at N_1. lambda_1,ref = lambda_ref,1.
- M1 Budgets. Map budget list B = {200 x 2^k, k = 0 to 10} = 200, 400, ..., 204800 steps (proposal, the p2 list extended by one doubling); flows use B / 20 time units, the same steps. N_c = 204800 steps; primary budget b_P = 1600 steps (80 time units) (proposal: one of the list, below the resolvable horizon of GALI_4). A series indicator is read at the first recorded grid step not before b.
- M2 Reference labels rho and sets R, W, S: "Panel".
- M3 Pairing and sums. eps_pair(n) as `Diagnostics.eps_pair`; eps_sum(n) = |sum_i lambda_i(n)| (map and F3 sum is zero). eps_det and eps_symp from the residual monitor of every `est` chunk, as a health check only.
- M4 Verdicts and detection time. Table V1 gives, for each indicator X, the score and "chaotic iff" at budget b with n = n(b) and n' the grid step nearest n / 10; otherwise "regular"; "undecided" for a non-finite value, a degenerate frame or a value at the Float64 floor beyond the resolvable horizon below. A verdict is stable from b_k if it equals the verdict at N_c(X) and is decided for every later budget, and b_k <= N_c(X) / 4 (proposal: persists over two doublings). t_det(X, o) is the smallest such b_k. Outcome for an orbit with rho in {R, C}: correct (stable, equals rho), wrong (stable, differs), undetected. Censored time t~_det = t_det if correct, else 2 N_c(X). M_X(A) = median of t~_det over A.
  - Resolvable horizon of GALI_k: n_res(k) = (10 gali_floor_k)^(-1 / (2 (k - 2))) for k >= 3 (the generic 2-torus law G_k = n^-2(k-2) meeting ten times the floor `2 k effective_eps`), about 8.7e6 for k = 3 and about 2.7e3 for k = 4 (estimates from the floor formula, not measured); n_res(2) is unbounded. N_c(X) = the largest budget of B not above n_res for GALI_k, N_c for all other indicators: so N_c(GALI_4) = 1600 steps. The unequal horizon is reported.
  - Table V1 (all numbers proposal; zeta marked "pilot" is calibrated, see Pilot calibration):

| X | Score | Chaotic iff |
|---|-------|-------------|
| LE (rule of rho) | lambda_1(n), r_LE = g(n) / g(n') | r_LE >= 5 and lambda_1(n) >= phi(n) |
| GALI_2 (SALI) | G_2(n) | G_2(n) <= zeta |
| GALI_3 | G_3(n) | G_3(n) <= zeta n^-2 |
| GALI_4 | G_4(n) | G_4(n) <= zeta n^-4 |
| FLI | r_FLI = fli(n) / fli(n') (column `fli`, log form, basis maximum) | r_FLI >= 5 |
| OFLI | r_OFLI on column `ofli` | r_OFLI >= 5 |
| MEGNO | r_MEGNO on column `Ybar20_1` | r_MEGNO >= 5 |

  zeta = 1e-3 (pilot, proposal; the regular G_k n^(2(k-2)) is O(1) in the published laws, so zeta sits below it). The ratio rules are the p2 R1 rules (regular r is about 1.2 to 3: s = ln n + b for FLI and the regular MEGNO level, chaotic r near 10).
- M5 Agreement and divergence. A_XY(b) = fraction of orbits of a set with equal verdicts, decided for both; U(b) = fraction of orbits, decided for all of I_X, with not all verdicts equal; A_min(b) = min over pairs. Cohen kappa per pair and the contingency tables reported.
- M6 Convergence time n_conv (H1c) and spread R(n) (H2a): "Hypotheses".
- M7 GALI slopes (H3c): least-squares slope of ln G_k on ln n over recorded n in [100, 1000], with the standard error of the fit reported.
- M8 Integrator and estimator effects (H2b, H2c): "Hypotheses". All differences are signed and reported with their bootstrap interval.
- M9 CLV angles (H4). The unstable set U is the module rule (E60, P30): {i : lambda_i >= `unstable_fraction` lambda_1} of the pilot spectrum of the `clv` item itself, `unstable_fraction` 0.1 (proposal); the set U' = {i : lambda_i(N_1) >= 0.1 lambda_1,ref} from the `est1` spectrum is reported beside it for comparison and decides nothing. The stable set = {d + 1 - i : i in U}; theta_min = the minimum principal angle between span of the CLVs of U and span of the CLVs of the stable set (module `ClvResult` principal angles), sampled at every handoff of the window; reported per orbit as a quantile summary (a histogram on a log10 grid, not the raw series). For F3 (two zero exponents) U = {1}, stable = {4} when the pilot agrees; pairs inside the zero block are tangent by construction (clv-ginelli R2) and are excluded.
- M10 Cost. Wall time, thread-nanoseconds per orbit-step per arm and per cell, tangent-vector count (k), memory per orbit (the arms' state bytes), precision, backend, recorded per item; the cost ratio continuous over discrete RGS is a recorded line.

## Budget

Environment limits (`/_config/environment.md`): this computer, at most 23 cores, RTX 5060 8 GB (not used), no wall-clock limit stated; the wall cap of this study is 24 hours (proposal). Thread-hours at one thread per orbit task.

Unit costs c = nanoseconds per step of a full-spectrum L5 run (k = d), one thread:
- F3 (measured): 2245 ns (continuous-qr impl notes, "Performance": 4.49 ms for 2000 steps of orbit C with KahanLi8, discrete RGS spectrum, indicative, benchmark environment, 1 thread). Continuous QR 0.36 of the discrete time (continuous-qr verification, R1, line "R1").
- Maps (estimates, not measured at these dimensions): Y3 800, Y4 N = 2 800, N = 3 1500, N = 4 2400, N = 5 3500, N = 6 4800, N = 7 6300, N = 8 8000, N = 9 9900, N = 10 12000 ns (N = 6 to 10 extend the quadratic c(N) = 100 N^2 + 200 N, which reproduces N = 2 to 5 exactly; a d^3 law at 3.5 ns per d^3 would give 28000 ns at N = 10, which the cost sensitivity below covers), scaled from the measured standard-map L5 line of 207.6 ns per step (p3-abstention Budget) by roughly d^2.5. The gali verification measured Benettin k = 1 at 1462 ns and GALI K = 4 at 2697 ns on the N = 100 chain (criterion 20 (V)), which fixes only the ratio 1.85 used for `ind4`. The pilot replaces every estimated c.
- Other factors (estimates): L1 about 0.5 c, L3 and L4 and L5 about 1.0 c, L4b about 1.1 c (Geist1990-type ratios 1.00 to 1.17 as a guide, never an oracle); `ind2` 1.0 c, `ind4` 1.9 c, `ind2f` 1.2 c; Double64 47 times the Float64 CPU cost (risk K20, measured on maps; an upper bound for flows, where the KahanLi8 step is about 4 times).

Orbit counts: at most 120 orbits per cell (3 classes x 40): maps 20 cells, with the sum of c over the cells equal to 100000 ns, so the sum of c over the 2400 map orbits is 120 x 100000 ns = 12.0 ms per step of all of them; flows 240 orbits.

| Item | Orbits x steps | Arithmetic | Thread-hours |
|------|----------------|------------|--------------|
| scr, maps | 4096 starts per cell, 20 cells, 1e5 steps | 100000e-9 s x 4096 x 1e5 x 0.5 | 5.69 |
| scr, F3 | 20480 starts, 1e5 steps | 2.048e9 steps x 0.5 x 2245 ns | 0.64 |
| est1 + est2, maps | 2400 x 2^20 | 12.0e-3 s x 1.0486e6 x (4.4 + 4.4) c | 30.76 |
| est1 + est2 + cqr, F3 | 240 x 2^20 | 5.39e-4 s x 1.0486e6 x (8.8 + 0.72) c | 1.49 |
| ind2 + ind4, maps | 2400 x 204800 | 12.0e-3 s x 2.048e5 x 2.9 c | 1.98 |
| ind2f + ind4, F3 | 240 x 204800 | 5.39e-4 s x 2.048e5 x 3.1 c | 0.10 |
| dsub, maps | 240 x 204800 | 1.2e-3 s x 2.048e5 x 1.5 x 47 | 4.81 |
| dsub, F3 | 24 x 204800 | 5.39e-5 s x 2.048e5 x 1.5 x 47 | 0.22 |
| hint (9 arms), F3 | 240 x 2.1e6 | 240 x 2.1e6 x 2245 ns | 0.31 |
| hcqr, F3 | 240 x 7e4 | 240 x 7e4 x 2245 ns x 1.72 | 0.02 |
| clv, maps and F3 | window 1e5 plus transients up to 2 x 2e4 (1.4e5 steps), 1.1 x forward | maps 12.0e-3 s x 1.4e5 x 1.1 c = 0.51, F3 0.02 | 0.53 |
| controls and RP1 to RP4 | a few thousand orbit-steps of 1e6; the d = 20 control at 12000 ns, 5 methods | estimate | 0.02 |
| Pilot (Pilot calibration) | 36 starts per cell, 22 cells, reduced horizons | the old line of 1.0 (12 starts per cell) times 3; a direct count of the pilot arms gives about 0.3, so the line is a bound | 3.0 |
| Total before safety | | | about 49.6 |
| With safety factor 2 (proposal) | | | about 99.1 |

Estimates: every map line (the c values for d > 2, the Double64 factor on flows, the `ind` factors, the pilot). Measured or quoted: the F3 c, the CQR ratio, the standard-map line. Wall time on 23 threads at 50 percent parallel efficiency (11.5 effective threads, the p2 pessimistic bound): about 8.6 hours for 99.1 thread-hours, under the 24 hour cap, and the 23 core limit of `environment.md` is respected. Sensitivities (the same method as the draft: every line scaled): (a) a d^3 law for the map c (28000 ns at N = 10, 1.75 times the line sum of the table) gives about 165 thread-hours with safety and about 14.3 hours of wall time, under the cap; (b) every line 3 times the estimate gives about 297 thread-hours with safety and about 25.9 hours of wall time, over the 24 hour cap by 1.9 hours (P31). The est1 and est2 lines of the map cells are 62 percent of the total before safety; the T_f cut of P4 acts on the `hint` line only (0.31 thread-hours). The cap is the stopping rule of "Stopping rules"; the pilot rule is in "Pilot calibration".

Memory and storage: the series per item are of the order of 120 grid points times up to 36 values at d = 10 (experiments Amendment D125, R40): the earlier estimate of at most 0.4 GB (10 values) is too low; the store size is recomputed with the D125 capacity formula at the pilot, cap 5 GB (proposal) (p2: 559 MB; p3-abstention: 902 MB). CLV store-all needs d(d + 1)/2 doubles per step: about 44 MB per orbit at N = 5 and about 168 MB at N = 10 (d = 20) with a 1e5 step window (`clv_bytes`), 23 orbits at once about 1 GB and 3.9 GB; the checkpointed form is available if the free memory is lower. The series store at d up to 20 is outside the d = 10 of the estimate above and is recomputed at the pilot (P33). The store is under `data/p3-higher-dimensions-2/` (git-ignored; this file writes nothing there).

Measured costs. The table above is the estimate made before the pilot. The pilot projection replaces it for the decision on the cap: 146.9 thread-hours and 8.0 wall hours on 23 threads, or 293.9 and 16.0 with the safety factor 2, under the 24 hour cap ("Calibration values", item 2).

Audit line "Budget" (estimate, before the pilot): about 99.1 thread-hours with safety (about 165 in the d^3 case, about 297 in the 3 times cost case), about 8.6 wall hours (14.3 and 25.9), core limit 23 respected; the 3 times case is over the 24 hour cap (P31).

## Analysis plan

Every figure and table and the hypothesis it decides. All use stored series and tables.

| # | Item | Content | Decides |
|---|------|---------|---------|
| T1 | Panel | counts per cell and class, short cells, ambiguous and U counts, confusion design class against rho, set sizes R, W, S per family, Lambda_90 per cell | context |
| T2 | Controls and gate | exact-exponent errors of Y5 and Y4 eps = 0; RP1 to RP4 values and verdicts | gate; REPRODUCES |
| T3 | H1a, H1b | Delta_QR and the L1-L5 difference: fractions, intervals, worst orbits, by system and N | H1 |
| T4 | H1c | n_conv medians by W and S, Q_conv, censored shares | H1 |
| T5 | Pairing | eps_pair at N_1 and its maximum by estimator, class, system, N; share above the pair threshold of D126 item 1 (P22) | reported |
| F1 | Finite-time spectra | lambda_i(n) series for one orbit per class and cell, all members | none |
| T6 | H2a | R(n_H2) medians, M_W / M_S with intervals, by family | H2 |
| T7 | H2b | m_a(A) per arm, I_eff, E_eff, Q_IE, the slope of the integrator deviation against step per method | H2 |
| T8 | H2c | b_q(h), slopes, rho_int, with intervals | H2c |
| F2 | Integrator and estimator effects | m_a(A) against step and order; CQR bias against h for q = 2, 4 | none |
| T9 | Verdict tables | per indicator, set, budget: verdict shares, outcomes, A_XY, kappa, U, A_min | H3 |
| T10 | H3a, H3b | U(b_P), A_min(b_P), Q with intervals, by family | H3 |
| T11 | Detection times | M_X(S), M_X(W) per indicator, censored and uncensored, with the unequal horizon of GALI_4 | H3 |
| T12 | H3c | slopes per orbit, pattern fit, identified dimension against N, by system and N | H3 |
| F3 | GALI laws | GALI_k(n) per class with predicted slopes | none |
| T13 | H4 | theta_min quantile summaries per class, system, cell | descriptive |
| F4 | CLV angles | empirical distribution functions of theta_min | descriptive |
| T14 | Cost | thread-ns per orbit-step per arm, cell and N; the cost ratios; K19 record | reported |
| T15 | Flags and health | flag counts, failed chunks, excluded orbits | reported |

Rules for the analysis:
- H1, H2, H3 are decided with the numbers of this file and nothing else, in the order H1, H2, H3. No threshold is tuned after a look at panel data.
- Any analysis not listed is labelled "exploratory". Results are reported by system, by N, by cell and by class as well as pooled by family.
- The report cites only keys present in `/_config/bibliography/references.bib` and never an item of `unverified.md`. Keys used in this file (all checked present): Skokos2003a, Skokos2010, Skokos2007, SkokosManos2016, AntonopoulosManosSkokos2010, Geist1990. Keys the report may add (checked present): Maffione2011a, KuptsovParlitz2012, Ginelli2007, Ginelli2013, Darriba2012, Hinse2010, Zotos2017, KahanLi1997, Omelyan2002, Sales2026, Chaoticus2025. No threshold of this study comes from the literature: all are set here.
- Known limits, stated in advance: GALI orders up to 4 only, so for N >= 4 H3c cannot say which torus dimension above 3 a regular orbit has; one parameter pair per Y4 regime and two for Y3; wrapped coordinates only; F3 at two energies; the sticky class is defined by an exponent rule, not by island geometry; chaotic orbits of different integrators are compared at set level only; GALI_4 is resolvable to about 2.7e3 steps in Float64 on a 2-torus.

## Pilot calibration

The calibration is closed. The pilot of the replaced study (36 starts per cell on streams disjoint from the panel) set the values in "Calibration values"; nothing in this file may be changed by a pilot.

Health pilot. Before the freeze the same pilot (same starts, same label) runs with the D133 code. It passes if `diagnostics_warnings` holds no row for an arm other than `clv`; such a row stops the freeze and goes to the owner. Result (2026-12-22, code 23e29d0, 23 threads, 792 starts): the first run failed on order 2 of the continuous QR at step 1/10 (72 of 72 starts) and led to Q7; the second run, with the guard of Q7, passes. No arm other than `clv` has an exceeded diagnostic or a health error in any cell. The `clv` arms have 54 starts with a health error and six rows above 5 percent (`y3-a`, `y4-n5-w`, `y4-n9-w`, `y4-n10-w`, `f3-e8`, `f3-e12`), the case Q3 covers. Report of the second run: `workspaces/study/stages/02-panel/output/p3-higher-dimensions-2-pilot-report.json` (not study data). The pooled share of the first pilot hid the cells that later failed, so the per-cell rows are read here. A horizon of 1e4 steps cannot show a rare exceedance of the 2^20 step runs. The D133 verification covered that length for the 12 failed chunks only (L1 and L3); the other arms have not run at full length.

## Seeds

Seed 20261012 (`numerics-defaults.toml`); a stream is the seed combined with a label by `stream_seed(seed, label)` (Analysis, `stats.jl`, as p1 and p2). The labels keep the text of the replaced study, because the panel was drawn and the pilot was run with them: `p3-higher-dimensions/screen/<cell>`, `.../draw/<cell>/<class>`, `.../frame/<arm>/<orbit id>/<member>`, `.../dsub/<cell>`, `.../pilot/<purpose>/<cell>`, `.../control/<name>`. The bootstrap uses the seed 20261012 with the label of the statistic.

## Stopping rules

Unit of work = chunk (runner): the items of one arm in one cell, resumable.

- Chunk failure: a non-finite value; a health error (`NumericalHealthError`: orthogonality, determinant, symplecticity or sum above their multipliers of `numerics-defaults.toml`, the guard `E_max` of the continuous QR); a first-chunk cost above 3 times its line; for `clv` a health error of kind `pilot` (a non-positive gap of the pilot spectrum, module E60), `unstable set` or `run`, named by orbit (a deterministic failure repeats on the rerun and is final, R39 item 3; P28); a Double64 item that disagrees with its Float64 item on the orbit coordinates by more than 1e-10 over the first 100 steps for regular orbits and the first 5 steps otherwise (proposal, p3-abstention). A failed chunk is rerun once on the CPU; a second failure is final and its orbits are "excluded, failed twice".
- The campaign stops if more than 5 percent of the chunks fail twice (proposal) or the wall cap of 24 hours is reached. Failed chunks of the `clv` arms are not counted (`stop_exempt`): there are 37 of them against a limit of 32 failures, H4 decides nothing, and a non-positive pilot gap is an expected property of regular orbits (54 of 792 pilot starts), not a defect.
- CLV orbits. The runner flags every orbit of a failed chunk "excluded". For H4 only, an orbit of a failed `clv` chunk is kept if every failure reason of the chunk is a health error of kind `pilot` and the orbit itself has none. T13 and T15 report, per cell and class, the orbits kept, the orbits with a `pilot` error and the orbits lost for another reason.
- A control that exceeds its bound stops the analysis (defect report, H1 control gate).
- Early stopping on scientific results: none. No hypothesis is decided from partial data. The panel is one draw (no rounds): the set sizes are checked after the `est1` arm only for the "not decidable" count, and no indicator verdict is opened before all `est1` chunks are closed.
- Amendments are logged before any panel data exist; a change after the first panel chunk is a new preregistration.

## Machine-readable blocks

The module `experiments` reads two TOML blocks of this file (spec `experiments-spec.md`, "Sixth scope of the module", R29 and R34; decisions D125 to D131; P1). The first TOML block of the file is the panel block (the reader takes its `[panel]` table); the run block is the second (the reader merges the `[run]` tables of all blocks). They are part of the text that is frozen and hashed. Every value is either a transcription of the prose above or a key the library requires that the draft does not give, listed in "Open points" P18 to P30 (all decided 2026-12-07) with its "(proposal)" mark. A disagreement between a block and the prose is a transcription defect to correct before the freeze; the prose is the reference. The module decides no science (D125). Cell ids are lowercase in the grammar: Y3-a is `y3-a`, Y4-N2-w is `y4-n2-w`, Y4-N10-s is `y4-n10-s`, F3-E8 is `f3-e8`. The class ids are the draft letters R (module name "regular"), T ("weak") and C ("strong"). `seed`, `tau` and `bigfloat_bits` are absent from the panel block and take the defaults of `numerics-defaults.toml` (20261012, 1, 256).

1. Panel block, scheme `systems` (R29, E44 to E54). `[panel.rules]` is "Orbit classes" (ratio_regular_max 3, ratio_chaotic_min 5, ratio_weak_min 50, floor_abs 1e-4, floor_log 3, weak_fraction 0.25, weak_quantile 9/10 for Lambda_90). Per cell: `n_start` 4096 (16384 for F3-E12), `scr_steps` 100000 with `scr_tau` 1 and `scr_back` 10 (t / 10), `quota` 40 per class, `d_fraction` 1/10 per class with `d_min` 2 (at least 2 per nonempty class). Cell parameters are the table "Systems and cells". Controls: "Panel", "Exact-exponent controls" (parameters P20).
2. Not in the blocks: the reference labels, the sets R, W, S and every hypothesis quantity (study analysis, module spec item 10).
3. Run block, arms. Integrator tables: `s2_<k>` (S2 Leapfrog DKD), `s8_<k>` (S8 PEFRL), `s12_<k>` (S12 KahanLi scheme 8) for k = 10, 20, 40, steps 1/10, 1/20, 1/40; `s12_20` is the reference integrator. Estimators: `cqr2`, `cqr4` (order 2 and 4, k = 4, guard 1e-2), `cqr2_h10` (as `cqr2`, guard 5e-2, only in `hcqr_10`) and `clv4`, `clv6`, `clv8`, `clv10`, `clv12`, `clv14`, `clv16`, `clv18`, `clv20`, `clv_f3` (P28). Specs: `tg_m` (FLI, MEGNO, SALI), `tg_f` (OFLI, FLI, MEGNO, SALI), `ga4_m` and `ga4_f` (GALI, K = 4). Draft arm to block arms:

| Draft arm | Block arms | Note |
|-----------|------------|------|
| `scr` | none | the panel builder screens every cell (`[[panel.cell]]`) |
| `est1` | `est1_m`, `est1_f` | all members frame a, k = d, 2^20 steps; flows on `s12_20`, lifted |
| `est2` | `est2_<method>_m`, `est2_<method>_f` | one arm per member (L1 a, L3 b, L4 c, L4b d, L5 e; P26) |
| `cqr` | `cqr_f` | `cqr2`, `cqr4`, frame f, 2^20 steps, `s12_20` |
| `ind2`, `ind2f` | `ind2_m`, `ind2_f` | `tg_m`, `tg_f`, 204800 steps |
| `ind4` | `ind4_m`, `ind4_f` | `ga4_m`, `ga4_f`, 204800 steps |
| `dsub` | `dsub_m`, `dsub_f` | orbits D, Double64, L1 and L5, k = d, 204800 steps |
| `hint` | `hint_10`, `hint_20`, `hint_40` | L5 with the three methods at step 1/k; 1e5, 2e5, 4e5 steps (T_f = 1e4; P27) |
| `hcqr` | `hcqr_10`, `hcqr_20`, `hcqr_40`, `hcqr_pefrl_20` | L5, `cqr2` (`cqr2_h10` at k = 10), `cqr4` on `s12_k`; 1e4, 2e4, 4e4 steps (T_c = 1000); the last arm is the PEFRL orbit of rho_int (P27) |
| `clv` | `clv_d4`, `clv_d6`, `clv_d8`, `clv_d10`, `clv_d12`, `clv_d14`, `clv_d16`, `clv_d18`, `clv_d20`, `clv_f3` | one estimator per d, window 1e5 |
| controls | `controls` | `orbits = "controls"`, `h1_check`, L1, L3, L4, L4b, L5, 2^20 steps |

4. Panel validity. `panel_prereg_sha256_accepted` holds the hash under which the reused panel was built (the frozen version of the replaced file, copy in study stage 02 output). No sealing amendment is needed.
5. Constraints of D126 to D131 on this draft, as applied. (a) D126, D127: thresholds in force are `pairing_const / (n_1 tau h) + R_sum` and the control tolerance of item 2; both default constants stand (P21, P22). Exponents of F3 items are per unit time. (b) D127: OFLI and GALI only on arms of the new kinds; every arm here carries `frames`; OFLI only in `ind2_f`, on flow cells. (c) D130: the OFLI frame check runs at the campaign start, for frame a at every F3 start; the `controls` arm lists no estimator and no GALI spec, and `vectors = "d"` takes the d of each control (so the `vectors` and `gali_k` checks against each control's d are not binding). (d) D131: the angle sets of a `clv` item are the CLVs of exactly U and its mirror (P28, P30); the orthonormalizer of every `clv` estimator is L4b and every `clv` arm is Float64, so the L6 rule is not triggered. (e) D128 to D131 change no number here.
6. Input check (2026-12-22, a scratch copy with a header hash; no pilot, panel or run): the panel block equals the block of the replaced file, the run block differs from it only by `stop_exempt = true` in the 10 `clv` arms and by the estimator `cqr2_h10` in the arm `hcqr_10`, and `plan_run` accepts both with the accepted panel: 20084 items in 645 chunks, 37 of them `clv`. Repeated on the frozen file.

```toml
[panel]
scheme = "systems"

[panel.classes]
regular = "R"
weak = "T"
strong = "C"

[panel.rules]
ratio_regular_max = 3
ratio_chaotic_min = 5
ratio_weak_min = 50
floor_abs = 1e-4
floor_log = 3
weak_fraction = 0.25
weak_quantile = "9/10"

[[panel.cell]]
id = "y3-a"
kind = "froeschle"
nu = "0.5"
kappa = "0.1"
mu = "1e-3"
n_start = 4096
scr_steps = 100000
scr_tau = 1
scr_back = 10
quota = { R = 40, T = 40, C = 40 }
d_fraction = { R = "1/10", T = "1/10", C = "1/10" }
d_min = 2

[[panel.cell]]
id = "y3-b"
kind = "froeschle"
nu = "2.0"
kappa = "0.5"
mu = "0.1"
n_start = 4096
scr_steps = 100000
scr_tau = 1
scr_back = 10
quota = { R = 40, T = 40, C = 40 }
d_fraction = { R = "1/10", T = "1/10", C = "1/10" }
d_min = 2

[[panel.cell]]
id = "y4-n2-w"
kind = "chain"
N = 2
K = "0.5"
eps = "0.1"
boundary = "open"
n_start = 4096
scr_steps = 100000
scr_tau = 1
scr_back = 10
quota = { R = 40, T = 40, C = 40 }
d_fraction = { R = "1/10", T = "1/10", C = "1/10" }
d_min = 2

[[panel.cell]]
id = "y4-n3-w"
kind = "chain"
N = 3
K = "0.5"
eps = "0.1"
boundary = "open"
n_start = 4096
scr_steps = 100000
scr_tau = 1
scr_back = 10
quota = { R = 40, T = 40, C = 40 }
d_fraction = { R = "1/10", T = "1/10", C = "1/10" }
d_min = 2

[[panel.cell]]
id = "y4-n4-w"
kind = "chain"
N = 4
K = "0.5"
eps = "0.1"
boundary = "open"
n_start = 4096
scr_steps = 100000
scr_tau = 1
scr_back = 10
quota = { R = 40, T = 40, C = 40 }
d_fraction = { R = "1/10", T = "1/10", C = "1/10" }
d_min = 2

[[panel.cell]]
id = "y4-n5-w"
kind = "chain"
N = 5
K = "0.5"
eps = "0.1"
boundary = "open"
n_start = 4096
scr_steps = 100000
scr_tau = 1
scr_back = 10
quota = { R = 40, T = 40, C = 40 }
d_fraction = { R = "1/10", T = "1/10", C = "1/10" }
d_min = 2

[[panel.cell]]
id = "y4-n6-w"
kind = "chain"
N = 6
K = "0.5"
eps = "0.1"
boundary = "open"
n_start = 4096
scr_steps = 100000
scr_tau = 1
scr_back = 10
quota = { R = 40, T = 40, C = 40 }
d_fraction = { R = "1/10", T = "1/10", C = "1/10" }
d_min = 2

[[panel.cell]]
id = "y4-n7-w"
kind = "chain"
N = 7
K = "0.5"
eps = "0.1"
boundary = "open"
n_start = 4096
scr_steps = 100000
scr_tau = 1
scr_back = 10
quota = { R = 40, T = 40, C = 40 }
d_fraction = { R = "1/10", T = "1/10", C = "1/10" }
d_min = 2

[[panel.cell]]
id = "y4-n8-w"
kind = "chain"
N = 8
K = "0.5"
eps = "0.1"
boundary = "open"
n_start = 4096
scr_steps = 100000
scr_tau = 1
scr_back = 10
quota = { R = 40, T = 40, C = 40 }
d_fraction = { R = "1/10", T = "1/10", C = "1/10" }
d_min = 2

[[panel.cell]]
id = "y4-n9-w"
kind = "chain"
N = 9
K = "0.5"
eps = "0.1"
boundary = "open"
n_start = 4096
scr_steps = 100000
scr_tau = 1
scr_back = 10
quota = { R = 40, T = 40, C = 40 }
d_fraction = { R = "1/10", T = "1/10", C = "1/10" }
d_min = 2

[[panel.cell]]
id = "y4-n10-w"
kind = "chain"
N = 10
K = "0.5"
eps = "0.1"
boundary = "open"
n_start = 4096
scr_steps = 100000
scr_tau = 1
scr_back = 10
quota = { R = 40, T = 40, C = 40 }
d_fraction = { R = "1/10", T = "1/10", C = "1/10" }
d_min = 2

[[panel.cell]]
id = "y4-n2-s"
kind = "chain"
N = 2
K = "3.0"
eps = "0.2"
boundary = "open"
n_start = 4096
scr_steps = 100000
scr_tau = 1
scr_back = 10
quota = { R = 40, T = 40, C = 40 }
d_fraction = { R = "1/10", T = "1/10", C = "1/10" }
d_min = 2

[[panel.cell]]
id = "y4-n3-s"
kind = "chain"
N = 3
K = "3.0"
eps = "0.2"
boundary = "open"
n_start = 4096
scr_steps = 100000
scr_tau = 1
scr_back = 10
quota = { R = 40, T = 40, C = 40 }
d_fraction = { R = "1/10", T = "1/10", C = "1/10" }
d_min = 2

[[panel.cell]]
id = "y4-n4-s"
kind = "chain"
N = 4
K = "3.0"
eps = "0.2"
boundary = "open"
n_start = 4096
scr_steps = 100000
scr_tau = 1
scr_back = 10
quota = { R = 40, T = 40, C = 40 }
d_fraction = { R = "1/10", T = "1/10", C = "1/10" }
d_min = 2

[[panel.cell]]
id = "y4-n5-s"
kind = "chain"
N = 5
K = "3.0"
eps = "0.2"
boundary = "open"
n_start = 4096
scr_steps = 100000
scr_tau = 1
scr_back = 10
quota = { R = 40, T = 40, C = 40 }
d_fraction = { R = "1/10", T = "1/10", C = "1/10" }
d_min = 2

[[panel.cell]]
id = "y4-n6-s"
kind = "chain"
N = 6
K = "3.0"
eps = "0.2"
boundary = "open"
n_start = 4096
scr_steps = 100000
scr_tau = 1
scr_back = 10
quota = { R = 40, T = 40, C = 40 }
d_fraction = { R = "1/10", T = "1/10", C = "1/10" }
d_min = 2

[[panel.cell]]
id = "y4-n7-s"
kind = "chain"
N = 7
K = "3.0"
eps = "0.2"
boundary = "open"
n_start = 4096
scr_steps = 100000
scr_tau = 1
scr_back = 10
quota = { R = 40, T = 40, C = 40 }
d_fraction = { R = "1/10", T = "1/10", C = "1/10" }
d_min = 2

[[panel.cell]]
id = "y4-n8-s"
kind = "chain"
N = 8
K = "3.0"
eps = "0.2"
boundary = "open"
n_start = 4096
scr_steps = 100000
scr_tau = 1
scr_back = 10
quota = { R = 40, T = 40, C = 40 }
d_fraction = { R = "1/10", T = "1/10", C = "1/10" }
d_min = 2

[[panel.cell]]
id = "y4-n9-s"
kind = "chain"
N = 9
K = "3.0"
eps = "0.2"
boundary = "open"
n_start = 4096
scr_steps = 100000
scr_tau = 1
scr_back = 10
quota = { R = 40, T = 40, C = 40 }
d_fraction = { R = "1/10", T = "1/10", C = "1/10" }
d_min = 2

[[panel.cell]]
id = "y4-n10-s"
kind = "chain"
N = 10
K = "3.0"
eps = "0.2"
boundary = "open"
n_start = 4096
scr_steps = 100000
scr_tau = 1
scr_back = 10
quota = { R = 40, T = 40, C = 40 }
d_fraction = { R = "1/10", T = "1/10", C = "1/10" }
d_min = 2

[[panel.cell]]
id = "f3-e8"
kind = "henon_heiles"
energy = "1/8"
q2_lo = "-1/2"
q2_hi = "1"
p2_lo = "-1/2"
p2_hi = "1/2"
n_start = 4096
scr_steps = 100000
scr_tau = 1
scr_back = 10
quota = { R = 40, T = 40, C = 40 }
d_fraction = { R = "1/10", T = "1/10", C = "1/10" }
d_min = 2
integrator = { method = "KahanLi", scheme = "8", step = "1/20" }

[[panel.cell]]
id = "f3-e12"
kind = "henon_heiles"
energy = "1/12"
q2_lo = "-1/2"
q2_hi = "1"
p2_lo = "-1/2"
p2_hi = "1/2"
n_start = 16384
scr_steps = 100000
scr_tau = 1
scr_back = 10
quota = { R = 40, T = 40, C = 40 }
d_fraction = { R = "1/10", T = "1/10", C = "1/10" }
d_min = 2
integrator = { method = "KahanLi", scheme = "8", step = "1/20" }

[[panel.control]]
id = "y5-d4"
kind = "y5"
dimension = 4
mu = ["3", "2"]

[[panel.control]]
id = "y5-d10"
kind = "y5"
dimension = 10
mu = ["3", "2", "3/2", "5/4", "6/5"]

[[panel.control]]
id = "y5-d20"
kind = "y5"
dimension = 20
mu = ["3", "2", "3/2", "5/4", "6/5", "7/6", "8/7", "9/8", "10/9", "11/10"]

[[panel.control]]
id = "y4-eps0-n3"
kind = "chain_origin"
N = 3
K = "3.0"
eps = "0"
boundary = "open"
```

```toml
[run]
panel_prereg_sha256_accepted = ["9f4b179c98dcfc75d071523f47c3cc2f5900632ff09e1a8c5a72f6096079c96d"]   # the version of the replaced preregistration that the reused panel was built under

[run.primary]
tau = 1
eps = 1e-8                    # required by the library; unused (no L2 item)
direction = "pi/4"            # required by the library; not read on the new system kinds
coordinate_mode = "wrapped"   # maps; every flow arm sets coordinate_mode = ["lifted"]

[run.grid]
points_per_decade = 20
first_steps = 100
extra_fractions = [0.125, 0.19073486328125, 0.95367431640625]   # 1/8: T_c = 125 of H2c in the hcqr arms (A1 item 4); 3125/16384 and 15625/16384 of 2^20 steps: T = 1e4 and T_f = 5e4 of H2b at step 1/20 (A1 item 3)

[run.backend]
Float64 = "cpu"
Double64 = "cpu"

[run.health]
fail_fraction = 0.05
control_bound = 1e-4
control_methods = ["L1", "L3", "L4", "L4b", "L5"]
setup_check_steps = { R = 100, T = 5, C = 5, S = 5, X = 5, control = 5, control_elliptic = 5, control_hyperbolic = 5, h4 = 5 }
setup_check_tol = 1e-10
drift_bound = 1e6
rerun_attempts = 1
stop_failed_fraction = 0.05
first_chunk_cost_factor = 3.0
wall_cap_hours = 24

[run.budget.Float64]
ns_cpu_thread = 213000   # largest pilot cost of the line
safety = 2

[run.budget.Double64]
ns_cpu_thread = 4880000   # largest pilot cost of the line
safety = 2

[run.k19]
threads = 23

[run.verify]
backend_agreement = { per_orbit_sigma = 6.0, mean_standard_errors = 4.0 }
rerun_sample = 20

[run.pilot]
orbits_per_k = 36
horizon = 10000
seed_label = "p3-higher-dimensions/pilot"
clv_window = 1000

[[run.integrator]]
id = "s2_10"
method = "Leapfrog"
scheme = "DKD"
step = "1/10"

[[run.integrator]]
id = "s8_10"
method = "PEFRL"
step = "1/10"

[[run.integrator]]
id = "s12_10"
method = "KahanLi"
scheme = "8"
step = "1/10"

[[run.integrator]]
id = "s2_20"
method = "Leapfrog"
scheme = "DKD"
step = "1/20"

[[run.integrator]]
id = "s8_20"
method = "PEFRL"
step = "1/20"

[[run.integrator]]
id = "s12_20"
method = "KahanLi"
scheme = "8"
step = "1/20"

[[run.integrator]]
id = "s2_40"
method = "Leapfrog"
scheme = "DKD"
step = "1/40"

[[run.integrator]]
id = "s8_40"
method = "PEFRL"
step = "1/40"

[[run.integrator]]
id = "s12_40"
method = "KahanLi"
scheme = "8"
step = "1/40"

[[run.indicator]]
id = "tg_m"
kind = "tangent"
members = ["FLI", "MEGNO", "SALI"]
[run.indicator.budget.Float64]
ns_cpu_thread = 84200   # largest pilot cost of the line
safety = 2

[[run.indicator]]
id = "tg_f"
kind = "tangent"
members = ["OFLI", "FLI", "MEGNO", "SALI"]
[run.indicator.budget.Float64]
ns_cpu_thread = 4540   # largest pilot cost of the line
safety = 2

[[run.indicator]]
id = "ga4_m"
kind = "tangent"
members = ["GALI"]
gali_k = 4
[run.indicator.budget.Float64]
ns_cpu_thread = 87000   # largest pilot cost of the line
safety = 2

[[run.indicator]]
id = "ga4_f"
kind = "tangent"
members = ["GALI"]
gali_k = 4
[run.indicator.budget.Float64]
ns_cpu_thread = 4480   # largest pilot cost of the line
safety = 2

[[run.estimator]]
id = "cqr2"
kind = "cqr"
order = 2
vectors = 4
form = "auto"
penalty_factor = "auto"
orthogonality_tol = 1e-2
[run.estimator.budget.Float64]
ns_cpu_thread = 3450   # largest pilot cost of the line
safety = 2

[[run.estimator]]
id = "cqr2_h10"
kind = "cqr"
order = 2
vectors = 4
form = "auto"
penalty_factor = "auto"
orthogonality_tol = 5e-2   # order 2 at step 1/10 only (Q7)
[run.estimator.budget.Float64]
ns_cpu_thread = 3450   # largest pilot cost of the line
safety = 2

[[run.estimator]]
id = "cqr4"
kind = "cqr"
order = 4
vectors = 4
form = "auto"
penalty_factor = "auto"
orthogonality_tol = 1e-2
[run.estimator.budget.Float64]
ns_cpu_thread = 8050   # largest pilot cost of the line
safety = 2

[[run.estimator]]
id = "clv4"
kind = "clv"
vectors = 4
orthonormalizer = "L4b"
storage = "store"
block = 0
window = 100000
pilot_handoffs = 1000
transient_c = 120
transient_factor = 2
transient_cap = 20000
gap_exclude = []
unstable_fraction = 0.1
store_angles = "summary"
probabilities = ["1/100", "1/10", "1/2", "9/10"]
thresholds = [0.01, 0.001]
hist_lo = -6.0
hist_hi = 0.2
hist_bins = 62
[run.estimator.budget.Float64]
ns_cpu_thread = 62100   # largest pilot cost of the line
safety = 2

[[run.estimator]]
id = "clv6"
kind = "clv"
vectors = 6
orthonormalizer = "L4b"
storage = "store"
block = 0
window = 100000
pilot_handoffs = 1000
transient_c = 120
transient_factor = 2
transient_cap = 20000
gap_exclude = []
unstable_fraction = 0.1
store_angles = "summary"
probabilities = ["1/100", "1/10", "1/2", "9/10"]
thresholds = [0.01, 0.001]
hist_lo = -6.0
hist_hi = 0.2
hist_bins = 62
[run.estimator.budget.Float64]
ns_cpu_thread = 89500   # largest pilot cost of the line
safety = 2

[[run.estimator]]
id = "clv8"
kind = "clv"
vectors = 8
orthonormalizer = "L4b"
storage = "store"
block = 0
window = 100000
pilot_handoffs = 1000
transient_c = 120
transient_factor = 2
transient_cap = 20000
gap_exclude = []
unstable_fraction = 0.1
store_angles = "summary"
probabilities = ["1/100", "1/10", "1/2", "9/10"]
thresholds = [0.01, 0.001]
hist_lo = -6.0
hist_hi = 0.2
hist_bins = 62
[run.estimator.budget.Float64]
ns_cpu_thread = 125000   # largest pilot cost of the line
safety = 2

[[run.estimator]]
id = "clv10"
kind = "clv"
vectors = 10
orthonormalizer = "L4b"
storage = "store"
block = 0
window = 100000
pilot_handoffs = 1000
transient_c = 120
transient_factor = 2
transient_cap = 20000
gap_exclude = []
unstable_fraction = 0.1
store_angles = "summary"
probabilities = ["1/100", "1/10", "1/2", "9/10"]
thresholds = [0.01, 0.001]
hist_lo = -6.0
hist_hi = 0.2
hist_bins = 62
[run.estimator.budget.Float64]
ns_cpu_thread = 165000   # largest pilot cost of the line
safety = 2

[[run.estimator]]
id = "clv20"
kind = "clv"
vectors = 20
orthonormalizer = "L4b"
storage = "store"
block = 0
window = 100000
pilot_handoffs = 1000
transient_c = 120
transient_factor = 2
transient_cap = 20000
gap_exclude = []
unstable_fraction = 0.1
store_angles = "summary"
probabilities = ["1/100", "1/10", "1/2", "9/10"]
thresholds = [0.01, 0.001]
hist_lo = -6.0
hist_hi = 0.2
hist_bins = 62
[run.estimator.budget.Float64]
ns_cpu_thread = 522000   # largest pilot cost of the line
safety = 2

[[run.estimator]]
id = "clv_f3"
kind = "clv"
vectors = 4
orthonormalizer = "L4b"
storage = "store"
block = 0
window = 100000
pilot_handoffs = 1000
transient_c = 120
transient_factor = 2
transient_cap = 20000
gap_exclude = [2]
unstable_fraction = 0.1
store_angles = "summary"
probabilities = ["1/100", "1/10", "1/2", "9/10"]
thresholds = [0.01, 0.001]
hist_lo = -6.0
hist_hi = 0.2
hist_bins = 62
[run.estimator.budget.Float64]
ns_cpu_thread = 76400   # largest pilot cost of the line
safety = 2

# est1: same frame (a), all members; est2: each member its own frame (L1 a, L3 b, L4 c, L4b d, L5 e)
[[run.arm]]
name = "est1_m"
orbits = "P"
cells = ["y3-a", "y3-b", "y4-n2-w", "y4-n3-w", "y4-n4-w", "y4-n5-w", "y4-n10-w", "y4-n2-s", "y4-n3-s", "y4-n4-s", "y4-n5-s", "y4-n10-s"]
methods = ["L1", "L3", "L4", "L4b", "L5"]
vectors = "d"
frames = ["a"]
precisions = ["Float64"]
horizons = [1048576]

[[run.arm]]
name = "est1_f"
orbits = "P"
cells = ["f3-e8", "f3-e12"]
methods = ["L1", "L3", "L4", "L4b", "L5"]
vectors = "d"
frames = ["a"]
integrators = ["s12_20"]
coordinate_mode = ["lifted"]
precisions = ["Float64"]
horizons = [1048576]

[[run.arm]]
name = "est2_l1_m"
orbits = "P"
cells = ["y3-a", "y3-b", "y4-n2-w", "y4-n3-w", "y4-n4-w", "y4-n5-w", "y4-n10-w", "y4-n2-s", "y4-n3-s", "y4-n4-s", "y4-n5-s", "y4-n10-s"]
methods = ["L1"]
vectors = "d"
frames = ["a"]
precisions = ["Float64"]
horizons = [1048576]

[[run.arm]]
name = "est2_l1_f"
orbits = "P"
cells = ["f3-e8", "f3-e12"]
methods = ["L1"]
vectors = "d"
frames = ["a"]
integrators = ["s12_20"]
coordinate_mode = ["lifted"]
precisions = ["Float64"]
horizons = [1048576]

[[run.arm]]
name = "est2_l3_m"
orbits = "P"
cells = ["y3-a", "y3-b", "y4-n2-w", "y4-n3-w", "y4-n4-w", "y4-n5-w", "y4-n10-w", "y4-n2-s", "y4-n3-s", "y4-n4-s", "y4-n5-s", "y4-n10-s"]
methods = ["L3"]
vectors = "d"
frames = ["b"]
precisions = ["Float64"]
horizons = [1048576]

[[run.arm]]
name = "est2_l3_f"
orbits = "P"
cells = ["f3-e8", "f3-e12"]
methods = ["L3"]
vectors = "d"
frames = ["b"]
integrators = ["s12_20"]
coordinate_mode = ["lifted"]
precisions = ["Float64"]
horizons = [1048576]

[[run.arm]]
name = "est2_l4_m"
orbits = "P"
cells = ["y3-a", "y3-b", "y4-n2-w", "y4-n3-w", "y4-n4-w", "y4-n5-w", "y4-n10-w", "y4-n2-s", "y4-n3-s", "y4-n4-s", "y4-n5-s", "y4-n10-s"]
methods = ["L4"]
vectors = "d"
frames = ["c"]
precisions = ["Float64"]
horizons = [1048576]

[[run.arm]]
name = "est2_l4_f"
orbits = "P"
cells = ["f3-e8", "f3-e12"]
methods = ["L4"]
vectors = "d"
frames = ["c"]
integrators = ["s12_20"]
coordinate_mode = ["lifted"]
precisions = ["Float64"]
horizons = [1048576]

[[run.arm]]
name = "est2_l4b_m"
orbits = "P"
cells = ["y3-a", "y3-b", "y4-n2-w", "y4-n3-w", "y4-n4-w", "y4-n5-w", "y4-n10-w", "y4-n2-s", "y4-n3-s", "y4-n4-s", "y4-n5-s", "y4-n10-s"]
methods = ["L4b"]
vectors = "d"
frames = ["d"]
precisions = ["Float64"]
horizons = [1048576]

[[run.arm]]
name = "est2_l4b_f"
orbits = "P"
cells = ["f3-e8", "f3-e12"]
methods = ["L4b"]
vectors = "d"
frames = ["d"]
integrators = ["s12_20"]
coordinate_mode = ["lifted"]
precisions = ["Float64"]
horizons = [1048576]

[[run.arm]]
name = "est2_l5_m"
orbits = "P"
cells = ["y3-a", "y3-b", "y4-n2-w", "y4-n3-w", "y4-n4-w", "y4-n5-w", "y4-n10-w", "y4-n2-s", "y4-n3-s", "y4-n4-s", "y4-n5-s", "y4-n10-s"]
methods = ["L5"]
vectors = "d"
frames = ["e"]
precisions = ["Float64"]
horizons = [1048576]

[[run.arm]]
name = "est2_l5_f"
orbits = "P"
cells = ["f3-e8", "f3-e12"]
methods = ["L5"]
vectors = "d"
frames = ["e"]
integrators = ["s12_20"]
coordinate_mode = ["lifted"]
precisions = ["Float64"]
horizons = [1048576]

[[run.arm]]
name = "cqr_f"
orbits = "P"
cells = ["f3-e8", "f3-e12"]
estimators = ["cqr2", "cqr4"]
frames = ["f"]
integrators = ["s12_20"]
coordinate_mode = ["lifted"]
precisions = ["Float64"]
horizons = [1048576]

[[run.arm]]
name = "ind2_m"
orbits = "P"
cells = ["y3-a", "y3-b", "y4-n2-w", "y4-n3-w", "y4-n4-w", "y4-n5-w", "y4-n10-w", "y4-n2-s", "y4-n3-s", "y4-n4-s", "y4-n5-s", "y4-n10-s"]
indicators = ["tg_m"]
frames = ["a"]
precisions = ["Float64"]
horizons = [204800]

[[run.arm]]
name = "ind2_f"
orbits = "P"
cells = ["f3-e8", "f3-e12"]
indicators = ["tg_f"]
frames = ["a"]
integrators = ["s12_20"]
coordinate_mode = ["lifted"]
precisions = ["Float64"]
horizons = [204800]

[[run.arm]]
name = "ind4_m"
orbits = "P"
cells = ["y3-a", "y3-b", "y4-n2-w", "y4-n3-w", "y4-n4-w", "y4-n5-w", "y4-n10-w", "y4-n2-s", "y4-n3-s", "y4-n4-s", "y4-n5-s", "y4-n10-s"]
indicators = ["ga4_m"]
frames = ["a"]
precisions = ["Float64"]
horizons = [204800]

[[run.arm]]
name = "ind4_f"
orbits = "P"
cells = ["f3-e8", "f3-e12"]
indicators = ["ga4_f"]
frames = ["a"]
integrators = ["s12_20"]
coordinate_mode = ["lifted"]
precisions = ["Float64"]
horizons = [204800]

[[run.arm]]
name = "hint_10"
orbits = "P"
cells = ["f3-e8", "f3-e12"]
methods = ["L5"]
vectors = "d"
frames = ["a"]
integrators = ["s2_10", "s8_10", "s12_10"]
coordinate_mode = ["lifted"]
precisions = ["Float64"]
horizons = [500000]

[[run.arm]]
name = "hint_20"
orbits = "P"
cells = ["f3-e8", "f3-e12"]
methods = ["L5"]
vectors = "d"
frames = ["a"]
integrators = ["s2_20", "s8_20", "s12_20"]
coordinate_mode = ["lifted"]
precisions = ["Float64"]
horizons = [1000000]

[[run.arm]]
name = "hint_40"
orbits = "P"
cells = ["f3-e8", "f3-e12"]
methods = ["L5"]
vectors = "d"
frames = ["a"]
integrators = ["s2_40", "s8_40", "s12_40"]
coordinate_mode = ["lifted"]
precisions = ["Float64"]
horizons = [2000000]

[[run.arm]]
name = "hcqr_10"
orbits = "P"
cells = ["f3-e8", "f3-e12"]
methods = ["L5"]
estimators = ["cqr2_h10", "cqr4"]
vectors = "d"
frames = ["a"]
integrators = ["s12_10"]
coordinate_mode = ["lifted"]
precisions = ["Float64"]
horizons = [10000]

[[run.arm]]
name = "hcqr_20"
orbits = "P"
cells = ["f3-e8", "f3-e12"]
methods = ["L5"]
estimators = ["cqr2", "cqr4"]
vectors = "d"
frames = ["a"]
integrators = ["s12_20"]
coordinate_mode = ["lifted"]
precisions = ["Float64"]
horizons = [20000]

[[run.arm]]
name = "hcqr_40"
orbits = "P"
cells = ["f3-e8", "f3-e12"]
methods = ["L5"]
estimators = ["cqr2", "cqr4"]
vectors = "d"
frames = ["a"]
integrators = ["s12_40"]
coordinate_mode = ["lifted"]
precisions = ["Float64"]
horizons = [40000]

[[run.arm]]
name = "hcqr_pefrl_20"
orbits = "P"
cells = ["f3-e8", "f3-e12"]
methods = ["L5"]
estimators = ["cqr4"]
vectors = "d"
frames = ["a"]
integrators = ["s8_20"]
coordinate_mode = ["lifted"]
precisions = ["Float64"]
horizons = [20000]

[[run.arm]]
name = "clv_d4"
stop_exempt = true
orbits = "P"
cells = ["y3-a", "y3-b", "y4-n2-w", "y4-n2-s"]
estimators = ["clv4"]
frames = ["a"]
precisions = ["Float64"]
horizons = [100000]

[[run.arm]]
name = "clv_d6"
stop_exempt = true
orbits = "P"
cells = ["y4-n3-w", "y4-n3-s"]
estimators = ["clv6"]
frames = ["a"]
precisions = ["Float64"]
horizons = [100000]

[[run.arm]]
name = "clv_d8"
stop_exempt = true
orbits = "P"
cells = ["y4-n4-w", "y4-n4-s"]
estimators = ["clv8"]
frames = ["a"]
precisions = ["Float64"]
horizons = [100000]

[[run.arm]]
name = "clv_d10"
stop_exempt = true
orbits = "P"
cells = ["y4-n5-w", "y4-n5-s"]
estimators = ["clv10"]
frames = ["a"]
precisions = ["Float64"]
horizons = [100000]

[[run.arm]]
name = "clv_d20"
stop_exempt = true
orbits = "P"
cells = ["y4-n10-w", "y4-n10-s"]
estimators = ["clv20"]
frames = ["a"]
precisions = ["Float64"]
horizons = [100000]

[[run.arm]]
name = "clv_f3"
stop_exempt = true
orbits = "P"
cells = ["f3-e8", "f3-e12"]
estimators = ["clv_f3"]
frames = ["a"]
integrators = ["s12_20"]
coordinate_mode = ["lifted"]
precisions = ["Float64"]
horizons = [100000]

[[run.arm]]
name = "controls"
orbits = "controls"
methods = ["L1", "L3", "L4", "L4b", "L5"]
vectors = "d"
frames = ["a"]
precisions = ["Float64"]
horizons = [1048576]
h1_check = true
```

## Amendment rule

An amendment is a dated section with the parent commit, the replaced hash and the reason in the words of the evidence; the header holds the log. It is allowed only before the first chunk of this study.

## Amendment A1 (2026-12-22, decision rules and arms)

Approved by the owner on 2026-12-22 ("Εγκρίνω, commit, push"), in force. Parent commit ae03b864a2f7d8758297ef330597fa4c275cfdf7; replaces hash 3df510ba5a9c471cfe585c1b2055eb35334cf864a7c605c90d738a0ff9e462df. No chunk of this study has run (rule of "Amendment rule"). Requested by the owner on 2026-12-22 ("Ναι, σύνταξη A1") after a review of the design. The panel, the panel block and `panel_prereg_sha256_accepted` are unchanged. Where this section and an older part of the file differ, this section holds; it changes the prose and the run block.

### What was seen, and why

This amendment was written after hypothesis statistics were computed on test orbits. The test orbits are the 792 pilot starts and a second ensemble drawn for this purpose (streams `p3-higher-dimensions-2/a1-test/<cell>`); both are disjoint from the panel. No panel orbit was propagated and no stored chunk of the stopped run was read. Script: `verify/p3hd2-amendment-a1.jl`. Findings:

- H1c: the time to enter 5 percent of the final value is limited by the fluctuation of the finite-time exponent. Its median on S is 8.4e5 steps on F3 against a horizon of 1.05e6, so Q_conv cannot exceed about 1.2 there, and it is 8.4e5 to 1.0e6 on W in every tested cell. The threshold 10 cannot be reached whatever the methods do.
- H1a, H1b: with all orbits passing, the percentile bootstrap returns an interval of width zero. An exact interval at the level of H1 needs about 290 orbits to exclude 0.98; Y3 and F3 have 200 each.
- H2b: at T = 1e4 all eight differences of the set mean between integrators are within about 1.4 standard errors of zero (15 pilot orbits), and KahanLi order 8 against itself at another step gives a difference of the same size (0.003). E_eff is about 1e-5. Q_IE is near 400 and measures the orbit noise.
- H2c: at T = 1000 the order 2 bias is no longer in its asymptotic range: slope 1.29 (72 pilot starts), at the band edge 1.25.
- H3b: every median detection time on Y4 equals 200, the first budget, as in study p2-indicators (its H2). Q = 1 is the floor of the list.
- H3c: the panel holds no regular orbit for N >= 4 and four for N = 3.
- RP1 to RP3: no arm propagates the orbits C and D. `dsub`: no table or rule reads it.

Thresholds were not set from these numbers unless an item says so. The tests check only that a rule can come out either way.

### Replaced rules

1. H1a, H1b. The pass bound 1e-8 is unchanged. Rule: f >= 0.95 (was 0.98) with the exact (Clopper-Pearson) interval, per family. Reason: 0.95 is the highest round value that 200 orbits can support (all pass: lower limit 0.971). The exact interval at the level of the hypothesis replaces the bootstrap for every statistic that is a fraction of orbits: H1a, H1b, U of H3a, H3c.
2. H1c. Statistic: the agreement time n_agr, the smallest recorded n such that at every recorded k >= n the spread over the members of `est2`, max over i of (max minus min of lambda_i(k)), is at most 0.05 lambda_1,ref. This is the quantity of the headline claim (the methods agree after a regime-dependent time); L1 enters for i = 1. An orbit that never enters by N_1 gets N_1 and is counted. Q_agr = median over W divided by median over S. Rule unchanged: two thresholds (10, 3), per family with W and S decidable. n_conv of the old text is reported without a rule. Test values of Q_agr: Y3 7.9, Y4 6.4 (medians on S from 79 to 2.7e4 steps by cell, no orbit at 1 or at N_1), so the expected verdict is not SUPPORTED and the threshold is kept.
   - W has two entry criteria. The first (lambda_1(t_scr) / lambda_ref <= 0.2) selects slow convergence by itself. H1c, H2a and H3a are therefore also reported for the two parts of W apart, without a rule.
3. H2b. T_f = 5e4 time units (was 1e4; the noise of a set mean falls with T). d(A) = m(S2 at 1/10) - m_ref(A), the arm with the largest expected integrator error, named here in advance; reference KahanLi order 8 at 1/40; bootstrap over starts, paired by start. Null contrast: d_0(A) = m(S12 at 1/10) - m_ref(A), whose integrator error is negligible, so it holds the orbit noise only. E_eff as before, at T_f. Rule per set A in {W, S} of F3 that is decidable: SUPPORTED if the interval of d excludes 0 and its end nearer to 0 is at least 3 times the upper limit of E_eff; FALSIFIED if the interval of d contains 0 and lies inside +-0.05 m_ref (no integrator effect above 5 percent); otherwise INCONCLUSIVE. If the interval of d_0 excludes 0, the verdict is INCONCLUSIVE. The other arms and the slopes are reported with their intervals. Test (44 chaotic starts, T = 5e4): d = -0.0040, standard error 0.0019; d_0 = -0.0003, standard error 0.0011.
4. H2c. T_c = 125 time units (was 1000; the values at 1000 are reported). Rule for the two slopes: single threshold, slope >= q - 0.75 (was a band; a faster decrease than the nominal order is not a defect). rho_int band unchanged. This choice was made after the test values were seen (80 starts, T = 125: 1.85 for q = 2, 4.88 for q = 4, rho_int 1.00; T = 125 is the exact 1/8 of the horizon, so all steps record it), so H2c confirms a known property of the module and is reported as such; it never entered the verdict of H2.
5. H3b. The detection time is read on the recorded grid, not on the budget list: t_det(X) is the smallest recorded n >= 50 from which the verdict of X is decided, constant and equal to rho at every recorded step up to N_c(X), if n <= N_c(X) / 4. Below n = 50 the ratio rules compare with n' < 5, where the regular and chaotic ratios are not separated. A wrong or undetected orbit gets N_c(X) / 4 (was 2 N_c(X)), a lower limit; the old value gave GALI_4 (N_c = 1600) a censored time unrelated to the others. Q = max of M_X over all X divided by min of M_X over the X whose median is not censored; if every median is censored the family is not decidable. Rule unchanged: (10, 3). Test values (pilot, horizon 1e4): Y3 22, Y4 2.8. Medians at the floor of 50: GALI_4 on Y3, FLI on Y4. The budget list stays for H3a, which is unchanged.
6. H3c. The claim is limited to N = 2 (cells Y3-a, Y3-b, Y4-N2-w, Y4-N2-s, F3), where the panel has regular orbits. The four orbits of Y4-N3-w are reported. This study makes no statement about the torus dimension for N >= 3.
7. Family verdicts. A sub-rule is SUPPORTED if every decidable family supports it, FALSIFIED if at least one decidable family falsifies it, otherwise INCONCLUSIVE; at least two families must be decidable, except for the F3-only rules H2b and H2c. The old text did not say what one falsifying family does. The results by family are always reported beside the verdict. F3 may have fewer than 20 W orbits after relabelling (in the test 3 of the weak candidates of F3-E8 stayed in W), and is then not decidable for the rules on W. m_H1 = 9, m_H2 = 11 and m_H3 = 12 are unchanged.

### Removed

8. RP1, RP2, RP3. They repeat criteria 20a to 20d of the verified module `coupled-maps`, which the report cites. RP4 stays. T2 holds the controls and RP4.
9. Arms `dsub_m`, `dsub_f` (Double64). The flag `in_D` of the panel is not used.
10. Cells Y4-N6 to Y4-N9, both regimes, in every arm, with the estimators and arms of d = 12 to 18. They hold class C only (40 orbits each) and take about 54 percent of the thread time. Y4-N10 stays as the far end of the range. The orbits stay in the panel file and are not run. Family Y4 is N = 2, 3, 4, 5, 10.

### Added condition before the run

11. [Replaced by Amendment A2, item 1.] The run starts only after the `analysis` amendment for these systems is verified and has produced every table and verdict of this file from the pilot store (a dry run; its verdicts are not results).

### Run block

`extra_fractions` gains 0.125 (T_c = 125, an exact step of every `hcqr` arm) and 0.95367431640625 (T_f = 5e4 at step 1/20 of the 2^20 step arms); `hint_10`, `hint_20`, `hint_40` run 5e5, 1e6, 2e6 steps; the cells, arms and estimators of items 9 and 10 are gone. Nothing else changes. Text of "Machine-readable blocks", "Arms", "Budget" and "Analysis plan" that names the removed parts is superseded. Check with the planner on a scratch copy: 15976 items in 475 chunks, 29 of them `clv` (was 20084, 645 and 37); 31 arms (was 37); the stop rule of 5 percent is then more than 23 failed chunks. Cost: about 34 thread-hours by the shares of the pilot groups, against 85.1 projected for the frozen version, plus about 1 for the longer `hint` arms.

### Points for the owner

All four decided 2026-12-22 as proposed (owner: "Εγκρίνω, commit, push").

- A1-Q1. H1a and H1b at 0.95 with the exact interval (item 1). Decided: yes.
- A1-Q2. H3c limited to N = 2 (item 6), or a panel extension with regular starts near the elliptic point for N >= 3 (an `experiments` amendment and a new panel). Decided: limit now, extension as a later study.
- A1-Q3. Remove N = 6 to 9 and `dsub` (items 9, 10; changes P3 and P13). Decided: yes.
- A1-Q4. Analysis code and dry run before the run (item 11). Decided: yes.

## Amendment A2 (2026-12-22, dry run and readings of the rules)

Approved by the owner on 2026-12-22 ("Εγκρίνω, commit, 02"), in force. Parent commit a51a3688088ea739b3fab59ff8e8b082542541df; replaces hash 553dbf236611ba69af1a20c80732af3c360ae015c913abd9fb98e9cab5c574c2. No chunk of this study has run (rule of "Amendment rule"). It carries out point P143 of `analysis` Amendment D136 (`analysis-spec.md`; owner, 2026-12-22: "Εγκρίνω, commit, push"). Where this section and an older part of the file differ, this section holds. No threshold, hypothesis, set size, cell, arm or horizon of the study changes; the panel block and the run block are unchanged.

### What was seen, and why

- The pilot store cannot give every verdict, as A1 item 11 asks: every arm ends at 1e4 steps, the store was written before A1, and 125 time units (H2c) are not a recorded step of its `hcqr` arms; T_f of H2b is not reached.
- Writing the analysis specification showed places where the rules can be read in more than one way. They are fixed here before any data of the study exist. No new statistic was computed for this amendment. The test values of A1 were known; items 3 to 7 were not chosen from them.

### Items

1. Dry run (replaces A1 item 11). The run starts only after `analysis` Amendment D136 is verified and has produced every table and every verdict line of this file from a dry run. The dry run is a test campaign written by the runner: the arms of this study, a test panel drawn with another seed, and N_1, N_c and T_f divided by 8 (T_c, n_H2, t_scr and the thresholds unchanged). Its store lies outside `data/`. A set with fewer than 20 orbits may give "not decidable" there. Its verdicts are not results, are not reported as evidence, and change no rule of this file. If it shows a defect of a rule, the change is a new amendment before the first chunk and says what was seen.
2. lambda_1(t_scr) in the first criterion of W is read from the L5 series of `est1` at 1e5 steps. The screening value is not stored (experiments P138).
3. H2c uses every F3 start of the panel, the orbits with label U included, as its text says; the by-set lines show U apart.
4. H3a. U and A_min are taken on the same orbits: those of W whose verdicts at b_P are decided for all of I_X. The family needs at least 20 of them.
5. H3b. A bootstrap replicate in which every median is censored counts as Q = 1. This can only make SUPPORTED harder.
6. RP4 (b) passes if at least 80 percent of the chaotic orbits that have a fit are within the 30 percent, the share of RP4 (a). An orbit passes if every k with at least three recorded points in the fit range passes. Orbits without a fit are counted.
7. Verdicts. A ratio rule with a value at n' that is not positive is undecided, and a reference label with g(N_1 / 10) <= 0 is U. n' is the nearest recorded step, a tie going to the larger one. The parts of W reported by A1 item 2 are disjoint: orbits that meet the first criterion, and orbits that meet the second only.

## Amendment A3 (2026-12-23, orbits kept for H4 and one reading)

Approved by the owner on 2026-12-23 ("Εγκρίνω όλα"; "Εγκρίνω, commit, 02"), in force. Parent commit e12d1c8b36ba18804187d2c50f74e2efbbba9921; replaces hash 72e00bda916383ad69a08d5e28c49031a706e550fbd76f3dbcf9b29410e1277f. No chunk of this study has run (rule of "Amendment rule"). Where this section and an older part of the file differ, this section holds. No threshold, hypothesis, set size, cell, arm, horizon, panel block or run block changes. H1, H2, H3, H2c and RP4 are not affected by items 1 and 2.

### What was seen, and why

- The dry run of A2 item 1 (`analysis` Amendment D136, verification report, finding 2) had 6 F3 orbits with a health error of kind `unstable set` (test panel, ids 822, 826, 865, 889, 910, 938). An error of this kind says that the pilot spectrum of that orbit gives an unstable set that is empty or larger than d / 2. Under the present rule one such orbit removes every other orbit of its chunk from H4: 82 orbits without an error were lost, and F3 had no angles for the sets W and S.
- Both kinds are found from the pilot spectrum of one orbit before its covariant vectors are computed. Neither says anything about another orbit of the chunk.
- The runner leaves a chunk `ok` when the frame of a `clv` orbit breaks down and flags the orbit. The file did not say what happens to such an orbit. None occurred in the dry run.
- The rule was chosen from the error kinds and the counts, before the F3 angles of the 82 orbits were computed by the analysis. H4 has no decision rule.

### Items

1. CLV orbits (replaces the condition of "Stopping rules", bullet "CLV orbits"). For H4 only, an orbit of a failed `clv` chunk is kept if every failure reason of the chunk is a health error of kind `pilot` or `unstable set` and none names the orbit. With any other reason in the chunk no orbit is kept. T13 and T15 count an orbit with an `unstable set` error among those lost for another reason.
2. An orbit whose frame broke down in a `clv` chunk (flag `breakdown_tau`) is lost for H4 only and is counted among those lost for another reason.
3. H2b (reading). d, d_0 and E_eff are taken on the same orbits: those of the set that have every value the three need. One bootstrap resample serves all three.

## Calibration values

Taken from Amendment A2 of the replaced file (2026-12-08, owner: zeta "Μένει 1e-3", N_1 and T_f "Καμία περικοπή", CLV cap "Μένει 20000"). "Unchanged" below means unchanged from the frozen version of that file. The pilot ran before D133; D133 changes thresholds, not the integration, so the costs and scores are kept.

1. zeta (key 1): unchanged, 1e-3. The zeta rule of the replaced file (its section "Pilot calibration") read at the first grid step not before 1600 (n = 1778) gives, per family and k, the geometric mean of the 5th percentile over pilot regular orbits and the 95th percentile over pilot chaotic orbits; the minimum over k and families is 4.0e-15 (Y4, GALI_4). Its premise fails: the pilot has 1 regular orbit in Y3 (of 72) and 3 in Y4 (of 648), so the 5th percentile is the smallest of one or three values, and in F3 (51 regular, 10 chaotic) the two classes do not separate at n = 1778 for any k (P95 chaotic above P5 regular). Uniform pilot starts rarely give regular orbits in these maps. The draft value stands; the numbers above are reported with the results.
2. Unit costs c and N_1 (key 2). Measured projection of the run: 146.9 thread-hours (estimate of "Budget" without screening and pilot: 40.2, ratio 3.65), 8.0 wall hours at the measured parallel efficiency 0.80 on 23 threads; with the safety factor 2, 293.9 thread-hours and 16.0 wall hours, under the 24 hour cap. The largest lines: `est1_m` 71.0, the four `est2` map arms 13.6 to 14.9 each, `dsub_m` 6.9, the ten `clv` arms 5.6 together. N_1 stays 2^20 and n_cls stays 40 (P31 options (b) and (c) not taken). Every `ns_cpu_thread` of the run block is replaced by the largest measured cost per orbit-step of the pilot groups of its line, rounded up to three figures (P24), safety 2 kept: Float64 213000 (L4b, y4-n10-s; was 12000), Double64 4880000 (L1, y4-n9-s; was 564000), `tg_m` 84200, `tg_f` 4540, `ga4_m` 87000, `ga4_f` 4480, `cqr2` 3450, `cqr4` 8050, `clv4` 62100, `clv6` 89500, `clv8` 125000, `clv10` 165000, `clv12` 191000, `clv14` 245000, `clv16` 346000, `clv18` 394000, `clv20` 522000, `clv_f3` 76400. Reason: with the old lines the first-chunk check (`first_chunk_cost_factor` 3) would pause every `clv` arm, `cqr4` and the map arms of the large chains. The pilot report's `budget_line_ns` of a spec arm reads the run-block line, not the spec line; the values here come from the spec lines.
3. CLV transient cap (key 3): unchanged, 20000 handoffs. Pilot n* (738 of 792 orbits with a positive gap): in the strong-chain cells at most 12015 (one orbit at the cap); in the weak-chain cells, y3-a and F3 the cap binds on 280 orbits (medians 2885 to 108696, maximum 4.5e6, g_min down to 2.7e-5), where no affordable cap reaches n*. Each orbit records whether the cap bound (`n_f`, `n_star`), reported beside H4 without a decision. 54 pilot orbits had a non-positive gap and no n* (F3 32 of 72, y3-a 4, weak chains 18), the health error `pilot` of P28; panel orbits of class R are expected to fail the same way and are counted, not lengthened.
4. T_f (key 4): unchanged, 1e4 time units. The P4 cut is for a run over the cap; the measured run fits, and the cut would save under 0.4 thread-hours (the `hint` arms project 0.375).
5. Memory and store (P33). CLV store-all per orbit from `orbit_bytes` of the run plan: 0.02 GiB (d = 4) to 0.49 GiB (d = 20); with 5.2 GiB free at the pilot (31.4 GiB total) and headroom 0.5 the launch capacity is 124 to 5 orbits, so no item is refused and the checkpointed form is not needed; a run with less than 1 GiB free refuses `clv20` at plan time. Series store: the pilot store of 792 starts at 141 grid points is 483 MB; scaled to the panel (1287 orbits) and the N_1 grid it is about 1.2 GB (a scaling, not the capacity formula), under the 5 GB cap.

## Open points for the owner

Q1 to Q6 decided 2026-12-22 as proposed (owner: "Δεκτά όλα, pilot").

Q1. Panel. Decided: keep the accepted panel. It was built by screening alone, D133 does not touch the screening, and no hypothesis quantity was computed on it. A new panel would need a new seed and about 6 thread-hours of screening (estimate of "Budget"), and would remove the overlap with the 81 chunks already run.
Q2. Name and store. Decided: the slug `p3-higher-dimensions-2` and the store `data/p3-higher-dimensions-2/`. The stopped run, its store and its preregistration stay as they are. The owner allows the runner to write in the new folder.
Q3. CLV failures. Decided: the two rules in "Stopping rules" (no count towards the stop rule; healthy orbits of a failed `clv` chunk are kept for H4). Without them one regular orbit without a gap removes up to 40 orbits.
Q4. Health pilot. Decided: repeat the pilot with the D133 code before the freeze, outside the study store.
Q5. Calibration. Decided: keep every value of "Calibration values".
Q6. Decisions P2 to P33. Decided: they stand as recorded in the replaced file, except P18 (sealing amendment, not needed) and P28 (its consequence for a chunk is changed by Q3).
Q7. Guard of order 2 at step 1/10. Raised by the first run of the health pilot. Decided 2026-12-22 (owner: "Ναι"): 5e-2 for that setting only, 1e-2 everywhere else.

## Input conflicts noted at drafting

- Documentation against code (re-checked 2026-12-07 after D125 to D131): the earlier conflict (the runner and `Analysis` accept the standard map only) is closed for `Experiments`; the readers of `Analysis` still assume the standard map (spec section "Analysis follow-up" holds the change list), so stage 04 needs an `analysis` amendment. Rule conflicts between D126 and this draft were P21, P22, P29, P30 (all decided 2026-12-07; the control gate now uses `control_bound` 1e-4).
- Catalog against reports: F3 is `verified` with the portrait at 200 x 200 (the paper's 500 x 500 not run); L8 and L12 are `verified` as CPU only; the continuous-qr spec text still says E_max 1e-3 while the code default is 1e-2 (review L6); the benchmark row for Geist1990 says CQR costs 40 times the discrete method, the module measured 0.36 (risk K5).
- Benchmark rows: the SALI row for 4D regular orbits gives "about 0.28" with no tolerance; the GALI row for the 6D map (Fig. 9) gives no parameters, so it is not used; the Froeschle exponent row notes a probable misprint in the Skokos2003a text.
- Risk K23 (D115 frame product on the device) and K25 (CLV source texts outside `data/literature/`) are open and do not block a CPU run.
- Known test-bound lesson (K24): continuous-qr criteria 8, 9, 11 and the clv-ginelli bound at start 19 were widened after the data; the pilot calibration and the disjoint seeds above are the guard against repeating it here.
