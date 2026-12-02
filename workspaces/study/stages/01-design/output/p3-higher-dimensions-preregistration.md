# Preregistration: p3-higher-dimensions

DRAFT for the stage 01 checkpoint (2026-11-19). Not frozen. Scope and value types were approved by the owner at checkpoint 1 on 2026-11-19 ("Approve scope"). Every number marked "(proposal)" is open to change at checkpoint 2; a number without that mark is a fact quoted from a cited file. After the freeze, changes are amendments, logged before any panel data exist.

## Header

| Field | Value |
|-------|-------|
| Study slug | p3-higher-dimensions (not the existing study `p3-abstention`, decision D92, research idea 23) |
| Paper | P3 of the paper sequence in `/_config/research-question.md`; research line R3 (scalable LE / CLV / indicator computation) |
| Claims tested | H1 tests claim C1 (asymptotic equivalence) for the full spectrum in dimensions 4 to 10 and for flows. H2 tests claim C2 (finite-time inequivalence) plus integrator effects on F3 and the own-discretization bias of the continuous QR. H3 tests claim C3 (diagnostic inequivalence) for GALI_k, MEGNO, FLI, OFLI, and the published GALI laws. H4 (CLVs) is descriptive and has no decision rule |
| Value types | FALSIFIES (H1, H2, H3: each has a metric and a numeric decision rule fixed before any data exists), REPRODUCES (rows of `/_config/bibliography/benchmarks.md`, checks RP1 to RP4 in "Hypotheses"), TOOL (a JOSS submission for `chaoslab`; the study uses only `verified` modules; the release tag is the owner's decision), NEGATIVE allowed (an unsupported hypothesis is reported with the same tables). NOT claimed: NOVEL (no prior-art check yet; risk K9; the prior art to check is in Open points P16) |
| Git SHA at freeze | not frozen; draft for the stage 01 checkpoint |
| SHA-256 of this file | not frozen; draft for the stage 01 checkpoint (rule at freeze as p2: the whole cell is replaced by the word SELF before hashing, UTF-8, LF) |
| Amendment log | none |

Value types, in the words of `/_config/value-types.md`:
- FALSIFIES: H1 to H3 each have a metric and a numeric decision rule below; the pilot may change only the keys listed in "Pilot calibration" and only by an amendment before panel data exist.
- REPRODUCES: independent confirmation of a published value, matching a `benchmarks.md` row within a stated tolerance. Only what those rows say is quoted; where a tolerance is not in the row it is this study's proposal and says so.
- TOOL: verified, reusable code other researchers can run. The run uses only catalog rows with `Status` = `verified` (Methods, scope check).
- NEGATIVE: a hypothesis that is not supported is reported with the same figures and tables as a supported one.

## Decision conventions

Used by every rule below.

- Orbit sets. R (regular), W (weak or sticky chaotic) and S (strong chaotic) are defined in "Panel" from reference labels. A set with fewer than 20 orbits (min_set, proposal) is "not decidable": reported with its count, neither pass nor fail. A decision that needs a family (Y3, Y4, F3) is taken per family; a hypothesis rule is the intersection over the decidable families (a hypothesis is SUPPORTED only if every decidable family supports it). At least two of the three families must be decidable for a SUPPORTED or FALSIFIED verdict; otherwise the verdict is INCONCLUSIVE (proposal).
- Intervals. Percentile bootstrap, orbits resampled with replacement within the set, 10^4 resamples (proposal, the p1 and p2 convention), seed 20261012 (`numerics-defaults.toml`). The interval level is 1 - 0.05 / m_H with m_H the number of statistics decided in hypothesis H (Bonferroni): m_H1 = 9, m_H2 = 11, m_H3 = 12 (proposal). No p-value is used anywhere.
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

- H1a (same stream, full spectrum). Metric Delta_QR = max over i of (max minus min over {L3, L4, L4b, L5} of lambda_i(N_1)), arm `est1`. An orbit passes if Delta_QR <= 1e-8 (proposal, the p1 H1a value). Statistic: the fraction f_a of eligible orbits that pass. Rule: single threshold f_a >= 0.98 (proposal, the p1 value), per family. Eligible: rho in {R, C} and no failed chunk.
- H1b (Benettin against QR). Metric |lambda_1^L1(N_1) - lambda_1^L5(N_1)| on `est1`. Pass if <= 1e-8 (proposal). Statistic and rule as H1a.
- H1c (regime-dependent convergence time of the spectrum, independent frames). Arm `est2` (each of L1 for lambda_1, L3, L4, L4b, L5 has its own seeded frame). For an orbit with rho = C: n_conv = the smallest recorded n such that for every recorded k >= n, every member m and every index i it has: |lambda_i^m(k) - lambda_i,ref| <= 0.05 * max(|lambda_i,ref|, 0.1 lambda_1,ref) (both numbers proposal), with lambda_ref the L5 value of `est1` at N_1. An orbit that never enters the band by N_1 gets n_conv = N_1 and is counted. Statistic: Q_conv = median over W of n_conv divided by median over S of n_conv. Rule: two thresholds (10, 3) (proposal; one decade, the p1 H3 convention, and the "regime-dependent" headline of `research-question.md`), per family that has both W and S decidable.
- Reported without a decision rule: eps_pair(n) for every spectrum run (`Diagnostics.eps_pair`, the maximum over i of |lambda_i + lambda_{d+1-i}|, estimator order), its value at N_1 and its running maximum, by estimator and class, and the share of items above the health multiplier `pairing_residual_tol` of `numerics-defaults.toml`. The continuous QR against the discrete spectrum is H2c.
- Control gate (as p1): the exact-exponent controls of "Panel" must satisfy |lambda_i(N_1) - lambda_exact,i| <= 1e-8 (proposal) for every discrete method; a violation is a defect report that blocks the analysis, not a result.

### H2 (claim C2 plus integrator effects)

Statement: finite-time spectra disagree most in weak chaos and sticky orbits; on F3 the integrator order and step change the estimates more than the choice of estimator; the continuous QR's own-discretization bias (continuous-qr stage 04, main finding) is tested here.

- H2a (finite-time disagreement by regime). Arm `est2`. R(n) = max over i of (max minus min over the members of lambda_i(n)) divided by lambda_1,ref. n_H2 = 1e4 steps for maps and T_H2 = 500 time units (1e4 steps) for flows (proposal, the p1 n_H2). Statistics: M_W = median over W of R(n_H2), and the ratio M_W / M_S. Rules: M_W two thresholds (0.10, 0.05) (proposal, the p1 values); M_W / M_S two thresholds (3, 1.5) (proposal). Both must be SUPPORTED. R on the regular set is reported as an absolute spread (lambda_ref is near zero), without a rule.
- H2b (integrator effect against estimator effect, F3 only). Integrator arms: S2 `Leapfrog`, S8 `PEFRL`, S12 `KahanLi` (order 8) at steps 1/10, 1/20, 1/40 (9 arms, proposal), reference arm KahanLi order 8 at 1/40; each with L5 on the same start set, horizon T_f = 1e4 time units (proposal). Estimator arms on the KahanLi8 orbit at step 1/20: L1, L3, L4, L4b, L5 and L8 at orders 2 and 4. Chaotic orbits of different integrators separate after a few Lyapunov times, so the comparison is on set means (not orbit by orbit): m_a(A) = mean over A of lambda_1^a(T_f); I_eff(A) = max over integrator arms other than the reference of |m_a(A) - m_ref(A)|; E_eff(A) = max over estimator arms other than L5 of |mean over A of (lambda_1^e - lambda_1^L5)| (paired, same orbit); the continuous QR enters E_eff with its order 4 only, order 2 is reported (proposal). Statistic: Q_IE(A) = I_eff(A) / E_eff(A) for A in {W, S} of F3. Rule: two thresholds (3, 1) (proposal). Also reported: Q with E_eff restricted to the discrete estimators (round-off level, so trivially large: stated so), and the slope of ln |m_a - m_ref| against ln(step) per method against its order (2 for S2, 4 for S8, 8 for S12), no rule.
- H2c (own-discretization bias of the continuous QR, F3). Orbits: all F3 starts of the panel on a KahanLi8 grid at steps 1/10, 1/20, 1/40, horizon T_c = 1000 time units (proposal; the bias was 5.4e-4 at t = 60 and 0.095 at t = 1000 for h = 1/20, continuous-qr verification, criteria 20 and main finding). b_q(h) = max over i of |lambda_i^CQR,q(T_c) - lambda_i^L5(T_c)| on the same orbit grid, q in {2, 4}. Statistics: the log-log slope of the set median of b_q(h) over the three steps, for q = 2 and q = 4; and the ratio rho_int = median b_4 on a PEFRL orbit at step 1/20 divided by median b_4 on the KahanLi8 orbit at step 1/20 (set level, same starts; the discrete spectrum of the same orbit is the baseline, so the orbit error cancels). Rules: slope bands [q - 0.75, q + 0.75] (proposal; the verification measured 1.99 and 4.36 on orbit C); rho_int band [0.5, 2] (proposal). Decided on the pooled F3 set R, W and S together, reported by set.
- Combination. H2 is SUPPORTED if H2a and H2b are SUPPORTED, FALSIFIED if either is FALSIFIED, otherwise INCONCLUSIVE. H2c is decided and reported separately: it tests a property of the module, not claim C2.

### H3 (claim C3 in higher dimensions)

Indicator set I_X: GALI_2 (= SALI), GALI_3, GALI_4, MEGNO, FLI on every system; OFLI on F3 only (maps have no vector field, catalog I6). Verdict rules per indicator are in "Metrics", table V1. Budget lists and the primary budget b_P are in "Metrics" M1.

- H3a (classification divergence at a fixed budget). On W at b_P: U(b_P), the share of orbits whose verdicts over I_X are not all equal, and A_min(b_P), the smallest pairwise agreement. Rules: U two thresholds (0.20, 0.10) (proposal, the p2 H1 values), A_min upper bound <= 0.80 (proposal). U on S at b_P is reported as a negative control.
- H3b (detection-time divergence). On S: M_X = median over S of the censored detection time t~_det(X) (M4), Q = max_X M_X / min_X M_X. Rule: two thresholds (10, 3) (proposal, the p2 H2 values).
- H3c (GALI_k and the regular-torus dimension; the published laws). On R, for each orbit the least-squares slopes s_k of ln GALI_k against ln n, k = 2, 3, 4, over the recorded n in [100, 1000] (proposal; GALI_4 on a 2-torus reaches the Float64 floor near n = 2.7e3, so the window ends below it, gali verification, criterion 12). Predicted slope pattern for a generic N-torus (N the number of degrees of freedom) from Skokos2007 and SkokosManos2016 (benchmarks.md, rows "GALI_k, regular orbit on N-dim torus" and "GALI_k, symplectic maps"): 0 for k <= N and -2 (k - N) for N < k <= 2N, generic deviation vectors. An orbit passes if all three slopes are within 0.5 (proposal; the gali verification used bands of 0.3) of the pattern of its system's N (Y3: N = 2; Y4: N = 2 to 5; F3: N = 2). Statistic: the fraction passing. Rule: single threshold >= 0.80 (proposal), per family. Orbits that fit the pattern of a smaller torus dimension s < N are reported as such (the identification part of the claim), not counted as passes.
- Combination. H3 is SUPPORTED if H3a, H3b and H3c are SUPPORTED, FALSIFIED if any is FALSIFIED, otherwise INCONCLUSIVE. H3c alone carries the "GALI_k identifies the torus dimension" claim and is reported on its own line.

### H4 (CLVs, descriptive; no decision rule)

H4 is descriptive, not a test. For the chaotic and weak or sticky sets (W, S) and for R, per system and cell: the distribution of the minimum principal angle theta_min between the span of the unstable CLVs and the span of the stable CLVs (definition in "Metrics" M9): the 1, 10, 50, 90 percent quantiles, the shares below 1e-2 and below 1e-3, and the log-log slope of the empirical distribution function between 1e-4 and 1e-1 (the clv-ginelli verification, R2, recorded these for the standard map, Y3 and F3: median 0.82, 0.47, 0.68, shares below 1e-2 of 0.005, 0.010, 0.020). Nothing is accepted or rejected on these numbers. Differences between classes and systems are described with the quantiles only.

### Reproduction checks (REPRODUCES; each is pass or fail, none enters H1 to H3)

All on Y3 with (nu, kappa, mu) = (0.5, 0.1, 1e-3) in the lifted state (x1, x2, p1, p2), deviation vectors (1,1,1,1) and (1,0,0,0) in the labelling of Skokos2003a Eq. (9) (coupled-maps spec, item 3): orbit C = (0.5, 0.5, 0, 0) and orbit D = (3, 0.5, 0, 0) in the module labelling (positions first). Tolerances are the ones of the coupled-maps and gali stage 04 criteria; the benchmark rows themselves print only the reference values.

- RP1 (SALI of C, Skokos2003a; row "SALI, 4D Froeschle map, orbits C and D"): reference "fluctuates around 0.28". Pass if the time average of SALI over n in [1e4, 1e5] lies in [0.1, 0.5] (proposal; the coupled-maps criterion 20a gave 0.295).
- RP2 (SALI of D): reference 1e-16 after about 4.7e3 iterations. Pass if SALI first falls below 1e-12 at an n in [1e3, 2e4] (proposal; criterion 20b gave 3947).
- RP3 (maximal exponent, Skokos2010, rows "Maximal Lyapunov exponent, 4D Froeschle map"): reference about 8e-3 for D at 1e6 (the 5e-2 printed in the Skokos2003a text looks like a misprint, benchmarks.md). Pass if lambda_1(1e6) of D lies in [5e-3, 1.5e-2] (proposal; criterion 20c gave 0.0087), and lambda_1(1e6) of C is <= 1e-4 (proposal; criterion 20d gave 1.07e-5).
- RP4 (GALI_k laws, SkokosManos2016, row "GALI_k, symplectic maps"): the row gives a 4D map (Y4 with N = 2, K = 0.5, beta = 0.05, so eps = 2 beta = 0.1) with a chaotic orbit of lambda_1 = 0.07, lambda_2 = 0.008 and a regular orbit with GALI_2 constant, GALI_3 about n^-2, GALI_4 about n^-4. The row does not give the starts, so the check is on this study's orbits of cell Y4-N2-w and Y3 regular orbits: pass if (a) the regular slopes of H3c fall in the bands [-0.1, 0.1], [-2.3, -1.7], [-4.3, -3.7] (proposal; the gali criterion 12b bands) for at least 80 percent (proposal) of the regular orbits of Y3 and Y4-N2-w, and (b) for chaotic orbits of Y3 and Y4-N2-w the decay rate of ln GALI_k against n, fitted where GALI_k lies between 1e-3 and 1e-12 of its start, is within 30 percent (proposal) of the sum of gaps predicted from the same orbit's measured spectrum (lambda_1 - lambda_2 for k = 2, adding lambda_1 - lambda_3, lambda_1 - lambda_4). The measured lambda_1, lambda_2 of the cell are reported beside 0.07 and 0.008 without a pass rule.
- The Geist1990 rows (CQR 40 times the discrete cost; Table II exponents) are not reproduction targets here: the continuous-qr report measured 0.36 of the discrete RGS time on F3 (R1, risk K5) and no F3 system matches the damped driven Toda chain. The cost ratio is reported as a recorded line only.

## Panel

Three system families, 12 cells. All starts are drawn by seeded rules; membership in a class is fixed by numeric rules applied to screening runs and to the reference arm, never by looking at an indicator under test.

### Systems and cells (all proposals except the sources)

| Family | Cell | System and parameters | Source of the parameters |
|--------|------|-----------------------|--------------------------|
| Y3 (d = 4) | Y3-a | `FroeschleMap(0.5, 0.1, 1e-3)` | Skokos2003a (benchmarks rows SALI orbits C, D) |
| Y3 | Y3-b | `FroeschleMap(2.0, 0.5, 0.1)` | the second parameter set of the coupled-maps verification; not a literature value |
| Y4 (d = 2N) | Y4-N{2,3,4,5}-w | `StandardMapChain(N, 0.5, 0.1; boundary = :open)` | K = 0.5, eps = 2 beta = 0.1: SkokosManos2016 Eq. (30) (N = 2); extended to N = 3 to 5 as derived in coupled-maps spec D103 |
| Y4 | Y4-N{2,3,4,5}-s | `StandardMapChain(N, 3.0, 0.2; boundary = :open)` | the (K, eps) pair of the coupled-maps and clv-ginelli verifications (eps = 2 beta, beta = 0.1) |
| F3 (d = 4) | F3-E8, F3-E12 | `HenonHeilesFlow()` at E = 1/8 and E = 1/12, starts on the section q1 = 0, p1 > 0 | E values from the approved scope; chaotic fractions 0.5455 and 0.0057 on the 100 x 100 portraits (henon-heiles verification, criterion 11) |

- Maps use the wrapped types (`WrappedFroeschleMap`, `WrappedStandardMapChain`, counts exact) for every run, as p2 (decision D28 and `numerics-policy.md`). Lifted-against-wrapped sensitivity is not run (Known limits).
- Flows run as `IntegratorMap` of the Systems flow with the integrator of the arm; the reference integrator of every arm not named in H2b is S12 `KahanLi` order 8 at step 1/20 (order 8 energy error 1.4e-14 at 1/20, henon-heiles verification, criterion 6). One step is the handoff (tau = 1). Time T = steps / 20.
- N is limited to 2 to 5: the integrator frame limit of risk K22 is n <= 25 degrees of freedom and is respected with margin; N = 6 to 10 is left out for cost (Open points P3).
- Y3-a is mostly regular with thin chaotic layers (orbit D has lambda_1 = 0.0087), Y3-b and Y4-s are strongly coupled, F3-E12 has almost no chaos. The classes of a cell that cannot be filled are recorded "short" and never filled from another class.

### Orbit classes: rules fixed before any data (proposals)

Quantities, for a start x: lambda_1(t) is the Benettin finite-time exponent (L1) with a seeded random unit vector; t = steps for maps and steps / 20 for flows; g(t) = t lambda_1(t); r(t) = g(t) / g(t / 10), with the value of g at the recorded grid point nearest t / 10 (20 points per decade). Floor phi(t) = max(1e-4, 3 ln t / t) (proposal: the regular finite-time law lambda_1 = O(ln t / t), Skokos2010 row of benchmarks.md, with the 1e-4 of the p2 LE rule).

- Screening: per cell N_start uniform starts on the torus [0, 2 pi)^d for maps (positions and momenta; the wrapped state), or `random_energy_start(E)` for F3, with stream label in "Seeds". N_start = 4096 per cell, 16384 for F3-E12 (proposal: the chaotic fraction there is 0.0057). Horizon t_scr = 1e5 steps (maps), 5000 time units (F3, also 1e5 steps), L1, Float64.
- Regular candidate: r(t_scr) <= 3 and lambda_1(t_scr) < phi(t_scr) (proposal; regular r is about 1.2 to 3).
- Chaotic candidate: r(t_scr) >= 5 and lambda_1(t_scr) >= phi(t_scr) (proposal, the p2 LE rule).
- Neither: ambiguous, excluded and counted per cell.
- Weak or sticky candidate (T): a chaotic candidate with r(t_scr) >= 50 (the exponent at t_scr / 10 is at most 0.2 of the exponent at t_scr, the p2 R4 stuck criterion in these variables; proposal) or with lambda_1(t_scr) <= 0.25 Lambda_90 (proposal), Lambda_90 being the 0.9 quantile of lambda_1(t_scr) over the chaotic candidates of the same cell. Strong candidate (C): a chaotic candidate that is not in T. No island-boundary geometry is used: the standard-map spec holds none, and a geometric definition would need new literature (as p2, R4).
- Draw: per cell and class (R, T, C) n_cls = 40 orbits (proposal), without replacement from the qualifying candidates, stream per cell and class. Upper bound 12 cells x 3 x 40 = 1440 orbits (1200 maps, 240 flows). A short class keeps what exists.
- Reference labels rho (the sets used in every hypothesis): from the L5 series of `est1` at N_1 with the same rule (R if r(N_1) <= 3 and lambda_1(N_1) < phi(N_1); C if r(N_1) >= 5 and lambda_1(N_1) >= phi(N_1); U otherwise, excluded and counted). Sets: R = rho R. W = rho C and (lambda_1(t_scr) / lambda_ref <= 0.2 or lambda_ref <= 0.25 Lambda_90 of the cell), with lambda_ref = lambda_1(N_1) (the p2 R4 and W2 definitions, restated). S = rho C and not W. The confusion table of design class against rho is reported.
- Duplicates and mirror pairs: none removed; orbits are treated as independent in the bootstrap (as p3-abstention). Maps with reflection symmetry can give mirror orbits; the screening draw is uniform so a mirror coincidence has probability near zero and is not excluded.
- Exact-exponent controls (not in any set): the Y5 hyperbolic `LinearSymplecticMap` at d = 4 and d = 10 (exact exponents ln |eigenvalue|), and Y4 with eps = 0 at N = 3 (N copies of Y1, bitwise; the origin spectrum of the chain Laplacian is exact, catalog Y4). Parameters fixed at stage 02 from exact eigenvalues. They run `est1` only.
- Double64 check subset D: 10 percent (proposal) of the orbits of each cell and class, drawn by a seeded stream from design classes only (never from labels), at least 2 per nonempty class.

## Methods

### Scope check against the catalogs

Every row the study uses has `Status` = `verified` (read in `/_config/catalogs/` on 2026-11-19). Qualifiers matter and are listed.

| Row | Method or system | `Status` | Use here |
|-----|------------------|----------|----------|
| Y3 | coupled standard maps / Froeschle 4D map | verified | family Y3 |
| Y4 | N coupled standard maps (2 <= N <= 100) | verified | family Y4, N = 2 to 5 |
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

All Float64, renormalization interval tau = 1, seeded random orthonormal frames, health multipliers `orthogonality_tol`, `pairing_residual_tol`, `det_residual_tol` of `numerics-defaults.toml` unchanged. Series are recorded on a grid of 20 points per decade, as p2. The API names are those of `src/Lyapunov`, `src/Indicators`, `src/Integrators` and `src/Tangent`.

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
- Continuous QR: step 2h with orbit grid h, the module guard `E_max` = 1e-2 (code value; the spec text still says 1e-3, continuous-qr review L6).
- CLV transients: n_f = n_b = 2 n*, n* = 120 / (g_min Dt) (clv-ginelli Amendment D124) from a pilot of 1000 handoffs (`clv_pilot`, `clv_nstar`), capped at 20000 handoffs (proposal). Reasons: the clv-ginelli verification showed a 300-handoff pilot gives a negative n* on a sticky F3 start (ArgumentError) and the 40 of the plan is met within noise on 12 of 13 cases but the spec's 25 is exceeded by up to 1.6 (R4).
- Precision: Float64 for all arms; Double64 on `dsub` (`bigfloat_bits` unused). Defaults of `numerics-defaults.toml` used unchanged: `seed`, `renorm_interval_tau`, `orthogonality_tol`, `pairing_residual_tol`, `det_residual_tol`. Overrides: `backend` below, `precision` per arm. No key of the file is filled by this study.

### Compute and backend

CPU first (23 cores, `environment.md`). A GPU is optional and only a backend choice recorded per item in the manifest, never a different result: it may be used for an arm only if the pending re-check of risk K23 (`verify/gpu.jl` since decision D115, an owner decision that writes `data/gpu-benchmark.toml`) has passed and the study's own per-spec record (as p2, K19) shows the device faster than 23 threads. In the M3 and p2 records every Float64 method resolved to the CPU (risk K19). The continuous QR and the CLV have no device kernel and run on the CPU only; Double64 does not compile for the device (K20). The budget below assumes CPU only.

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
- M9 CLV angles (H4). The unstable set U = {i : lambda_i(N_1) >= 0.1 lambda_1,ref} (proposal) and the stable set = {d + 1 - i : i in U}; theta_min = the minimum principal angle between span of the CLVs of U and span of the CLVs of the stable set (module `ClvResult` principal angles), sampled at every handoff of the window; reported per orbit as a quantile summary (a histogram on a log10 grid, not the raw series). For F3 (two zero exponents) U = {1}, stable = {4}; pairs inside the zero block are tangent by construction (clv-ginelli R2) and are excluded.
- M10 Cost. Wall time, thread-nanoseconds per orbit-step per arm and per cell, tangent-vector count (k), memory per orbit (the arms' state bytes), precision, backend, recorded per item; the cost ratio continuous over discrete RGS is a recorded line.

## Budget

Environment limits (`/_config/environment.md`): this computer, at most 23 cores, RTX 5060 8 GB (not used), no wall-clock limit stated; the wall cap of this study is 24 hours (proposal). Thread-hours at one thread per orbit task.

Unit costs c = nanoseconds per step of a full-spectrum L5 run (k = d), one thread:
- F3 (measured): 2245 ns (continuous-qr impl notes, "Performance": 4.49 ms for 2000 steps of orbit C with KahanLi8, discrete RGS spectrum, indicative, benchmark environment, 1 thread). Continuous QR 0.36 of the discrete time (continuous-qr verification, R1, line "R1").
- Maps (estimates, not measured at these dimensions): Y3 800, Y4 N = 2 800, N = 3 1500, N = 4 2400, N = 5 3500 ns, scaled from the measured standard-map L5 line of 207.6 ns per step (p3-abstention Budget) by roughly d^2.5. The gali verification measured Benettin k = 1 at 1462 ns and GALI K = 4 at 2697 ns on the N = 100 chain (criterion 20 (V)), which fixes only the ratio 1.85 used for `ind4`. The pilot replaces every estimated c.
- Other factors (estimates): L1 about 0.5 c, L3 and L4 and L5 about 1.0 c, L4b about 1.1 c (Geist1990-type ratios 1.00 to 1.17 as a guide, never an oracle); `ind2` 1.0 c, `ind4` 1.9 c, `ind2f` 1.2 c; Double64 47 times the Float64 CPU cost (risk K20, measured on maps; an upper bound for flows, where the KahanLi8 step is about 4 times).

Orbit counts: at most 120 orbits per cell (3 classes x 40): maps 10 cells, so the sum of c over the 1200 map orbits is 120 x 18000 ns = 2.16 ms per step of all of them; flows 240 orbits.

| Item | Orbits x steps | Arithmetic | Thread-hours |
|------|----------------|------------|--------------|
| scr, maps | 4096 starts per cell, 10 cells, 1e5 steps | 18000e-9 s x 4096 x 1e5 x 0.5 | 1.02 |
| scr, F3 | 20480 starts, 1e5 steps | 2.048e9 steps x 0.5 x 2245 ns | 0.64 |
| est1 + est2, maps | 1200 x 2^20 | 2.16e-3 s x 1.0486e6 x (4.4 + 4.4) c | 5.54 |
| est1 + est2 + cqr, F3 | 240 x 2^20 | 5.39e-4 s x 1.0486e6 x (8.8 + 0.72) c | 1.49 |
| ind2 + ind4, maps | 1200 x 204800 | 2.16e-3 s x 2.048e5 x 2.9 c | 0.36 |
| ind2f + ind4, F3 | 240 x 204800 | 5.39e-4 s x 2.048e5 x 3.1 c | 0.10 |
| dsub, maps | 120 x 204800 | 2.16e-4 s x 2.048e5 x 1.5 x 47 | 0.87 |
| dsub, F3 | 24 x 204800 | 5.39e-5 s x 2.048e5 x 1.5 x 47 | 0.22 |
| hint (9 arms), F3 | 240 x 2.1e6 | 240 x 2.1e6 x 2245 ns | 0.31 |
| hcqr, F3 | 240 x 7e4 | 240 x 7e4 x 2245 ns x 1.72 | 0.02 |
| clv, maps and F3 | window 1e5 plus transients up to 2 x 2e4, 1.1 x forward | maps 0.09, F3 0.02 | 0.11 |
| controls and RP1 to RP4 | a few thousand orbit-steps of 1e6 | negligible | 0.01 |
| Pilot (Pilot calibration) | 12 starts per cell and class, reduced horizons | estimate | 1.0 |
| Total before safety | | | about 11.7 |
| With safety factor 2 (proposal) | | | about 23.4 |

Estimates: every map line (the c values for d > 2, the Double64 factor on flows, the `ind` factors, the pilot). Measured or quoted: the F3 c, the CQR ratio, the standard-map line. Wall time on 23 threads at 50 percent parallel efficiency (11.5 effective threads, the p2 pessimistic bound): about 2.0 hours for 23.4 thread-hours. Sensitivity: if every map c is 3 times the estimate, the total with safety is about 70 thread-hours and about 6.1 hours of wall time, still under the 24 hour cap. The cap is the stopping rule of "Stopping rules"; if the pilot costs exceed three times the estimates, the owner decides at amendment A1 whether to reduce N_1 (Open points P4).

Memory and storage: the series per item are of the order of 120 grid points times up to 36 values at d = 10 (experiments Amendment D125, R40): the earlier estimate of at most 0.4 GB (10 values) is too low; the store size is recomputed with the D125 capacity formula at the pilot, cap 5 GB (proposal) (p2: 559 MB; p3-abstention: 902 MB). CLV store-all needs d(d + 1)/2 doubles per step: about 44 MB per orbit at N = 5 and a 1e5 step window (`clv_bytes`), 23 orbits at once about 1 GB; the checkpointed form is available if the free memory is lower. The store is under `data/p3-higher-dimensions/` (git-ignored; this file writes nothing there).

Audit line "Budget": about 23.4 thread-hours with safety (about 70 in the 3 times cost case), about 2.0 to 6.1 wall hours, core limit 23 respected.

## Analysis plan

Every figure and table and the hypothesis it decides. All use stored series and tables.

| # | Item | Content | Decides |
|---|------|---------|---------|
| T1 | Panel | counts per cell and class, short cells, ambiguous and U counts, confusion design class against rho, set sizes R, W, S per family, Lambda_90 per cell | context |
| T2 | Controls and gate | exact-exponent errors of Y5 and Y4 eps = 0; RP1 to RP4 values and verdicts | gate; REPRODUCES |
| T3 | H1a, H1b | Delta_QR and the L1-L5 difference: fractions, intervals, worst orbits, by system and N | H1 |
| T4 | H1c | n_conv medians by W and S, Q_conv, censored shares | H1 |
| T5 | Pairing | eps_pair at N_1 and its maximum by estimator, class, system, N; share above `pairing_residual_tol` | reported |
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
- Known limits, stated in advance: one parameter pair per Y4 regime and two for Y3; wrapped coordinates only; F3 at two energies; the sticky class is defined by an exponent rule, not by island geometry; chaotic orbits of different integrators are compared at set level only; GALI_4 is resolvable to about 2.7e3 steps in Float64 on a 2-torus.

## Pilot calibration

A pilot on streams disjoint from the panel (label in "Seeds"), run before any panel data, may change only these keys, by Amendment A1: (1) zeta of table V1 (rule: the geometric mean of the 5th percentile of G_k n^(2(k-2)) over pilot regular orbits at n = 1600 and the 95th percentile over pilot chaotic orbits, per k, then the minimum over k and the families), (2) the unit costs c of Budget and, if the cost exceeds three times the estimate, N_1, (3) the CLV transient cap. Every other number is fixed by this file. Lesson of risk K24: bounds calibrated on few starts fail at full size; the pilot uses at least 12 starts per cell and class and the panel seeds are disjoint from the pilot seeds.

## Seeds

Seed 20261012 (`numerics-defaults.toml`); a stream is the seed combined with a label by `stream_seed(seed, label)` (Analysis, `stats.jl`, as p1 and p2). Labels (proposal): `p3-higher-dimensions/screen/<cell>`, `.../draw/<cell>/<class>`, `.../frame/<arm>/<orbit id>/<member>`, `.../dsub/<cell>`, `.../pilot/<purpose>/<cell>`, `.../control/<name>`. The bootstrap uses the seed 20261012 with the label of the statistic.

## Stopping rules

Unit of work = chunk (runner): the items of one arm in one cell, resumable.

- Chunk failure: a non-finite value; a health error (`NumericalHealthError`: orthogonality, determinant, symplecticity or sum above their multipliers of `numerics-defaults.toml`, the guard `E_max` of the continuous QR); a first-chunk cost above 3 times its line; for `clv` an `ArgumentError` from a negative n* (rerun with the longer pilot); a Double64 item that disagrees with its Float64 item on the orbit coordinates by more than 1e-10 over the first 100 steps for regular orbits and the first 5 steps otherwise (proposal, p3-abstention). A failed chunk is rerun once on the CPU; a second failure is final and its orbits are "excluded, failed twice".
- The campaign stops if more than 5 percent of the chunks fail twice (proposal) or the wall cap of 24 hours is reached.
- A control that exceeds its bound stops the analysis (defect report, H1 control gate).
- Early stopping on scientific results: none. No hypothesis is decided from partial data. The panel is one draw (no rounds): the set sizes are checked after the `est1` arm only for the "not decidable" count, and no indicator verdict is opened before all `est1` chunks are closed.
- Amendments are logged before any panel data exist; a change after the first panel chunk is a new preregistration.

## Amendment rule

Pilot amendment A1 (before the panel run) and any later amendment follow p2 and p3-abstention: a dated section, the parent commit, the replaced hash, the reason in the words of the evidence. The header holds the log.

## Open points for the owner

P1. Run engine. `Experiments` (`run_plan.jl:88`, `run_record.jl:180`, `screening.jl:27`, `portrait.jl`) and `Analysis` are written for `StandardMap` only; the run block has no kind for Y3, Y4, F3, `ContinuousQR` or `ClvGinelli`, although `schema/run-store.md` has a `system` attribute. Options: (a) generalise the runner (a new module-build slug, risk K10 scope); (b) a study-local driver calling `propagate`, `propagate_cqr`, `propagate_clv` and writing the store layout; (c) both, in that order. The choice moves stage 02 and the TOOL claim. Not assumed here. Owner answer (2026-11-19): "Extend Experiments": a module-build amendment of `Experiments` (and of `Analysis` where its readers assume the standard map), verified before the freeze.
P2. Cells: two Y3 parameter sets (Y3-b is not a literature value); Y4 pairs (0.5, 0.1) and (3, 0.2); `:open` against `:ring`; F3 starts on the section q1 = 0.
P3. N = 2 to 5 only; N = 6 to 10 would add cost and the frame limit of K22 (n <= 25) still allows it.
P4. Horizons: N_1 = 2^20 (the p1 value is 1e7), N_c = 204800, flow step 1/20, T_f = 1e4, T_c = 1000, n_H2 = 1e4, b_P = 1600; and which to cut if the pilot costs exceed the estimates.
P5. Classification numbers: r thresholds 3, 5, 50; the floor 3 ln t / t with 1e-4; the weak cut 0.25 Lambda_90; n_cls = 40; screening size 4096 and 16384; t_scr = 1e5 steps.
P6. Sticky and weak are one class (T); no island-boundary geometry; F3-E12 will have short T and C cells (chaotic fraction 0.0057).
P7. F3 integrator table: S2, S8, S12 at 1/10, 1/20, 1/40 with the S12 order 8 at 1/40 as reference; an order 6 or the order 10 table S13 as an extra, and a Taylor (R1) reference tangent, are options.
P8. H2b design: set means because chaotic orbits separate; CQR order 4 only in E_eff; the thresholds (3, 1); H2c bands and the PEFRL cross-check.
P9. GALI rule: law-based chaotic test with zeta = 1e-3 (pilot), the resolvable horizon, the shortened N_c(GALI_4) = 1600, the H3c window [100, 1000], tolerance 0.5 and fraction 0.80; whether k > 4 for N = 5 should be added.
P10. Decision conventions: the three-outcome rules, Bonferroni with m_H1 = 9, m_H2 = 11, m_H3 = 12, and the requirement of at least two decidable families.
P11. MEGNO form on flows (the (2, 0) form chosen for uniformity with p2) and OFLI candidate A (the delivered form).
P12. CLV: the unstable set rule (0.1 lambda_1), the transient rule (2 n*, cap 20000), which classes enter, the histogram storage; H4 stays descriptive.
P13. Precision: Double64 check subset 10 percent; no BigFloat arm; GPU only after the K23 re-check (owner decision to run `verify/gpu.jl`), otherwise CPU only (the budget assumes CPU only).
P14. Safety factor 2 and the 24 hour wall cap; unit costs for d > 2 maps are estimates until the pilot.
P15. REPRODUCES tolerances (RP1 to RP4): anchored in the coupled-maps and gali stage 04 criteria because the benchmark rows print no tolerance; the Y4 N = 2 chaotic orbit of the 4D-map row has no recorded start, so RP4 is a law check on this study's orbits.
P16. NOVEL: not claimed. Before any claim, a prior-art check (risk K9) against research ideas 13 (LDI, SALI and GALI in high dimensions, Sales2026), 10 (GPU LE, CLV and indicators for N-dimensional maps, Chaoticus2025 as prior art), and 16 (indicators on Henon-like maps in higher dimension).
P17. TOOL: the release tag and the JOSS timing are the owner's decisions.

## Input conflicts noted at drafting

- Documentation against code: `src/Experiments/CONTEXT.md` describes the study runner generally and `build-order.md` lists "study p3" in M5, but the runner and `Analysis` accept the standard map only (P1).
- Catalog against reports: F3 is `verified` with the portrait at 200 x 200 (the paper's 500 x 500 not run); L8 and L12 are `verified` as CPU only; the continuous-qr spec text still says E_max 1e-3 while the code default is 1e-2 (review L6); the benchmark row for Geist1990 says CQR costs 40 times the discrete method, the module measured 0.36 (risk K5).
- Benchmark rows: the SALI row for 4D regular orbits gives "about 0.28" with no tolerance; the GALI row for the 6D map (Fig. 9) gives no parameters, so it is not used; the Froeschle exponent row notes a probable misprint in the Skokos2003a text.
- Risk K23 (D115 frame product on the device) and K25 (CLV source texts outside `data/literature/`) are open and do not block a CPU run.
- Known test-bound lesson (K24): continuous-qr criteria 8, 9, 11 and the clv-ginelli bound at start 19 were widened after the data; the pilot calibration and the disjoint seeds above are the guard against repeating it here.
