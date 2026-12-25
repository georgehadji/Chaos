# Spec: lyap-kantz

Library layer: TimeSeries (`_config/architecture.md`, "Module map"). Milestone M6 (`_config/build-order.md`, row "M6 P4"). Status: approved at the stage 01 checkpoint, 2026-12-25, with open points K1 to K8 settled as proposed. "Derived" marks a statement derived while drafting. "Drafting check" marks a throwaway numerical check in the session scratchpad: not a source, to be reproduced at stages 02 and 04.

## Scope

- Catalog row L18 (`_config/catalogs/lyapunov.md`): largest exponent lambda_1 of a scalar series from the mean separation of all neighbours in a ball, the method of Kantz1994.
- Kantz1994 itself has not been read: no open copy was found on 2026-12-25. The equations are taken from HeggerKantzSchreiber1999, by the same author, which states the estimator and refers to Kantz1994 for the analysis of its fluctuations (K1).
- Prerequisites: `embedding` (verified), for the delay vectors and the temporal window; `lyap-rosenstein` (verified), for the slope of a curve over a range of steps.
- Not in scope: choice of ball size, delay, window and fit range; loops over ball sizes and dimensions (one call per pair); a random subset of reference points (K7); the spectrum (row L16).

## Equations

Notation. Series s_0 .. s_{N-1}; dimension k, delay tau, delay vectors y_a = (s_a, s_{a+tau}, .., s_{a+(k-1)tau}), M = N - (k-1)tau of them; window w >= 0, number of followed steps n >= 1, ball size eps > 0 in the units of the series, least number of neighbours c_min >= 1. The source writes m, epsilon, n, t for k, eps, the reference vector and the step, and labels a delay vector by its last sample.

- E1. Reference vectors: a = 0 .. L-1 with L = M - n. Neighbours U_a: all b in 0 .. L-1 with |a - b| > w and max_m |s_{a+m tau} - s_{b+m tau}| <= eps. HeggerKantzSchreiber1999, text before Eq. (18) and Section VI.A. The limit L (K2) and the maximum norm (K3) are ours.
- E2. Mean separation of reference a after i steps, i = 0 .. n: D_a(i) = (1/|U_a|) sum over b in U_a of |s_{a+(k-1)tau+i} - s_{b+(k-1)tau+i}|. HeggerKantzSchreiber1999, Eq. (18), inner sum. It uses one sample, the last one of the vector, and not the whole vector.
- E3. Curve: S(i) = mean of ln D_a(i) over the references with |U_a| >= c_min and D_a(i) > 0; c(i) is their number (K4, K5). HeggerKantzSchreiber1999, Eq. (18), outer mean.
- E4. Estimate: lambda_1 = slope of S over a range of steps where S is linear, with the same slope for all k above some k_0 and for a range of eps. HeggerKantzSchreiber1999, text after Eq. (18). Per sample and in natural logarithm.

Differences from the method of row L17: all neighbours in a ball instead of the nearest one; the logarithm of a mean instead of the mean of logarithms; one sample instead of the whole vector.

## Algorithm

- A1. For every a find U_a by a direct search over b.
- A2. For the references with |U_a| >= c_min compute D_a(i), i = 0 .. n, then S(i) and c(i).
- A3. The slope over a range given by the caller is the fit of `lyap-rosenstein`, unchanged.

Output: the curve S(0) .. S(n), the counts c(0) .. c(n), and the number of neighbours |U_a| of every reference vector. The numbers of neighbours are part of the result, because they show how many vectors the ball size leaves out and which ones.

Inputs: series, k, tau, w, n, eps, c_min. None has a default (K4).

Input errors, raised before any work: every series error of the `embedding` spec with D141; k, tau, n or c_min below 1; w < 0; L < 2w + 2; eps not finite or not positive. Errors during the run: no reference has c_min neighbours (the ball is too small); c(i) = 0 for some i, for which S(i) does not exist.

## Invariants

- I1. b in U_a exactly when a in U_b; |a - b| > w for every pair. The pairs are the same for every i.
- I2. c(i) is at most the number of references with |U_a| >= c_min, and that number does not grow when eps shrinks or c_min grows.
- I3. exp S(0) <= eps, up to rounding (derived: at step 0 the sample belongs to the vector).
- I4. Multiplying series and eps by 2^e leaves every |U_a| and c(i) unchanged and adds e ln 2 to S(i), up to rounding; barring overflow and underflow (derived).
- I5. The result does not depend on the number of threads.

## Compute

- CPU only. One series is one job. The work is data-parallel over a; studies parallelise over series.
- Cost: k L^2 operations for the direct search and n times the number of pairs for the curve; the second part dominates for a large ball. Memory: the series and one mean per reference and step, or per thread; no list of pairs is needed.
- Element types binary64, double-double and arbitrary precision; narrower types are computed in binary64, as in D141.

## Oracle

- Analytic: s_i = 2^i and s_i = 2^-i, where every separation is multiplied by 2 or 1/2 at each step, so the slope is ln 2 or -ln 2 for every k, tau, w, eps and range (derived). Logistic recursion x -> 4x(1-x), exponent ln 2.
- Tangent-map exponent of the same orbit for the Henon recursion and the standard map, by a verified variational method of the library.
- Independent (stage 04): a Python script with the SciPy k-d tree, written from this spec and not from the library code, on the same series passed through files.
- Program `lyap_k` of the source, TISEAN 3.0.1, GNU General Public License version 2 (stage 04, only with the owner's consent, K8).

## Acceptance criteria

Unless stated: binary64, tau = 1, w = 9, c_min = 1. R is the range max - min of the series. Ranges of steps are given as i_1 to i_2. These are test settings, not recommendations.

1. s_i = 2^i with eps = 2^40 and 2^57, s_i = 2^-i with eps = 2^-20 and 2^-3, 60 samples, k = 1, 2, 3, tau = 2, w = 0 and 2, n = 10, range 0 to 10: |lambda_1 -+ ln 2| <= 32 eps_64, with eps_64 = 2^-52. Drafting check: at most 12.
2. Small case checked by hand: an integer series of at most 20 samples with a distance equal to eps, a reference without neighbours, one with fewer than c_min, and a mean separation equal to 0 at one step. Every |U_a| and c(i) equals the hand-derived one, S(i) within 4 eps_64.
3. On 300 seeded uniform samples, k = 1, 2, 3, tau = 1, 2, w = 0, 9, c_min = 1, 3, n = 6: |U_a| and c(i) equal a direct evaluation of E1 to E3 in 256-bit arithmetic, S(i) within 1e-12. I1 to I3 hold.
4. Logistic recursion, start 0.3, N = 10^4, k = 1, 2, 3, eps = 0.001, n = 14, range 1 to 4: |lambda_1 - ln 2| <= 0.01. Drafting check: at most 0.0042 on 7 starts.
5. Henon recursion of criterion 4 of the `embedding` spec, N = 10^4, k = 2 and 3, eps = 0.003 R, n = 20, range 1 to 6: within 4% of the tangent-map exponent of the same samples. Drafting check: 1.0% to 2.1% too high on 8 orbits.
6. Regular orbits of the standard map, the three orbits and the observable of criterion 6 of the `lyap-wolf` spec, N = 10^4, k = 2, 3, 5, eps = 0.01 R and 0.003 R, n = 100, range 1 to 100: |lambda_1| <= 1e-4. Drafting check: at most 1.7e-5.
7. Noise, 10^4 seeded uniform samples, k = 3, eps = 0.03, n = 14: S(1) - S(0) >= 2.5, and the slope over 1 to 14 at most 0.01 in absolute value. Drafting check on 8 seeds: at least 3.02, and at most 0.0017. The test records that the first step rises without chaos.
8. I4 with factors 2^-600, 2^-20, 2^20 and 2^600 on the series of criterion 5: identical |U_a| and c(i), slope within 1e-12.
9. Every input error and both run errors are raised, one test each; L = 2w + 2 is accepted, L = 2w + 1 is rejected.
10. Results with 1 and with 4 threads are bitwise identical.
11. The series of criterion 1 in binary64, double-double and arbitrary precision: slope within 32 units of 2^-52, or of the precision of the type. A binary32 series gives the result of the same values in binary64.
12. Stage 04, independent oracle: series of criteria 4 to 7 plus the standard map at K = 2 and K = 10, k = 1, 2, 3, 5, eps = 0.03 R and 0.01 R, w = 0, 9, c_min = 1, 5; a case without a reference is an error in both. Pass: identical |U_a| and c(i), S(i) and slopes within 1e-10. |U_a| may differ only by pairs whose distance equals eps within 1e-12 relative.
13. Stage 04, program of the source (K8): the comparison is defined after its source has been read. Without consent this criterion is dropped and the report says so.
14. Stage 04, report only: (a) logistic and Henon recursion at N = 100, 200, 500 on 20 segments each, over eps and c_min, beside the results of `lyap-rosenstein`; (b) local slopes of S(i) for the standard map at K = 2 and 10 over N, k and eps, and for the same samples in random order; (c) run time at N = 10^4.

## Limits to carry into study p4 (drafting checks)

Standard map, observable sin x + 0.6 cos x, start (0.3, 0.2), w = 9, c_min = 1. Slopes are S(i+1) - S(i) divided by the tangent-map exponent, from step 0.

- L1. The rise that every series shows ends after one step. For i >= 1 the sample in E2 lies after all samples of the vector (derived, for every tau). In random order the slopes are 9.61, 0.01, -0.10, 0.02 at K = 2, k = 3, N = 10^4, eps = 0.01 R. With the method of row L17 that rise lasts (k-1)tau + 1 steps. So the range can start at step 1 for every k.
- L2. K = 2 has a rough linear part: k = 3, eps = 0.01 R gives 2.61, 0.68, 0.86, 0.94, 0.90, 0.67 at N = 10^4 and 2.20, 0.79, 0.94, 1.02, 1.02, 0.74 at N = 10^5.
- L3. K = 10 has no linear part here either: k = 3 gives 1.46, 0.74, 0.33, 0.10, 0.03 at N = 10^4 (eps = 0.01 R) and 1.35, 0.91, 0.70, 0.29, 0.14 at N = 10^5 (eps = 0.003 R). From step 1 on it differs clearly from random order, whose slopes are below 0.08.
- L4. A small ball leaves few references: at K = 10, k = 5, N = 10^4, eps = 0.01 R only 309 of 9986 have a neighbour. In random order there are 2, and the curve is meaningless. The counts must be reported with every estimate.
- L5. c_min biases the estimate, because it keeps the dense regions. Logistic recursion, k = 2, N = 100, eps = 0.02 R: +5% on average with c_min = 1 and +35% with c_min = 5. The source warns of this and names ten neighbours as an example.
- L6. The logarithm of a mean is at least the mean of the logarithms, so for a ball that is not small the slope tends to be too high where the local growth varies: +2% for Henon in criterion 5, +0.6% for the logistic recursion at c_min = 1.
- L7. Short series, k = 2, 20 segments, N = 500, c_min = 1, eps = 0.05 R: logistic +3.9% on average, at most 8.4% (range 0 to 3); Henon +2.7%, at most 7.6% (range 0 to 5). At eps = 0.1 R Henon is 15% too low.

## Open points for the owner

- K1. Source: Eq. (18) of HeggerKantzSchreiber1999 in place of Kantz1994. The estimator is stated there by its author, but the analysis of the fluctuations and the numerical examples of Kantz1994 are missing. If the paper is supplied later, the spec is compared with it and amended. Proposal: accept, and name both keys in catalog row L18 at stage 05.
- K2. References and neighbours are taken from the first M - n vectors, as in `lyap-rosenstein` (R1), so all pairs are followed for all steps. Proposal: accept.
- K3. Maximum norm for the ball, with distances equal to eps inside. The source does not state the norm of the ball; it says of its other program, for the method of row L17, that there "the Euclidean norm is used". The maximum norm needs no squares, so no separation is lost to underflow. Proposal: accept.
- K4. eps and c_min are inputs without defaults, eps in the units of the series. Proposal: accept.
- K5. A reference whose mean separation is 0 at a step is left out of the mean at that step, and the count says so, as in `lyap-rosenstein` (R2). The source does not treat this case. Proposal: accept.
- K6. One eps and one k per call. The source asks for a comparison over both; study p4 makes it. Proposal: accept.
- K7. All reference vectors are used. The source says that a few hundred can be enough; a random subset would add a seed to the result. Proposal: accept.
- K8. The program `lyap_k` of the source can serve as a second comparison at stage 04, compiled outside the repository. Proposal: decide at stage 04, before any download.

## Sources

- HeggerKantzSchreiber1999: Section II.A (delay vectors, number of vectors), Section VI.A with Eq. (18) and Figures 16 and 17. Read in the preprint arXiv:chao-dyn/9810005 (`data/literature/embedding/arxiv_chao-dyn_9810005.pdf`, downloaded 2026-12-25), pages 16 and 17; Eq. (18) was checked on the page image. Equation and section numbers are those of the preprint and have not been compared with the printed article.
- Kantz1994: named as the origin of the method; not read.

## Amendment D144 (2026-12-25)

From the findings of the independent review at stage 04 (`../../04-verify/output/lyap-kantz-verification.md`). E1 to E4, A1 to A3 and criteria 1 to 14 are unchanged. Three statements of "Limits to carry into study p4" are corrected.

- L1, correction. "Ends after one step" holds only for a series without serial correlation, such as uniform noise or samples in random order. In a correlated series the later samples still depend on the samples of the vector, and the curve keeps rising until that dependence is lost. Checked with the linear recursion x -> phi x + Gaussian noise, N = 10^4, w = 50, eps = 0.03 R, k = 1 and 3: for phi = 0.9 the increments of S are about 1.5, 0.29, 0.15, 0.09, 0.07 and still 0.01 at step 10; for phi = 0.99 they are 0.17 at step 2 and 0.04 at step 10. So the range can start at step 1, but a rise after step 1 is not evidence of chaos, and random order is not a sufficient control. Study p4 also needs a control series with the same correlations.
- L4, correction. The number 309 is one orbit: rounding decides a chaotic orbit at K = 10, and other starts and another program gave 264 to 398. The statement is "a few hundred of 9986".
- L6, correction. That the logarithm of a mean is at least the mean of the logarithms bounds S(i), not its slope. The slope is too high because the difference of the two was observed to grow with i.
