# Spec: lyap-rosenstein

Library layer: TimeSeries (`_config/architecture.md`, "Module map"). Milestone M6 (`_config/build-order.md`, row "M6 P4"). Status: approved at the stage 01 checkpoint, 2026-12-24, with open points R1 to R7 settled as proposed. "Derived" marks a statement derived while drafting. "Drafting check" marks a throwaway numerical check in the session scratchpad: not a source, to be reproduced at stages 02 and 04.

## Scope

- Catalog row L17 (`_config/catalogs/lyapunov.md`): largest exponent lambda_1 of a scalar series from the mean logarithmic separation of nearest neighbours, Rosenstein1993.
- Prerequisites: `embedding` (verified), for the delay vectors and the exact neighbour outside a temporal window.
- Not in scope: correlation dimension (Rosenstein1993, Section 5.5), choice of the delay by autocorrelation and of the window by the mean period (R4), automatic choice of the fit range (R3), the two shortcuts of Section 5.4.

## Equations

Notation. Series s_0 .. s_{N-1}; dimension k, delay tau, delay vectors y_a as in E1 of the `embedding` spec, M = N - (k-1)tau of them (Rosenstein1993, Eqs. (5) and (6)); exclusion window w >= 0 and number of followed steps n >= 1, in samples. ||.|| is the Euclidean norm. The source writes m, J, i for k, tau, and the step.

- E1. Reference vectors: a = 0 .. L-1 with L = M - n. The neighbour b(a) minimises ||y_a - y_b|| over b in 0 .. L-1 with |a - b| > w. Rosenstein1993, Eqs. (7) and (8), with w in place of the mean period. The limit L, which lets every pair be followed for all n steps, is ours (R1).
- E2. Separation of pair a after i steps, i = 0 .. n: d_a(i) = ||y_{a+i} - y_{b(a)+i}||. Rosenstein1993, text after Eq. (9).
- E3. Divergence curve: S(i) = mean of ln d_a(i) over the pairs with d_a(i) > 0; c(i) is the number of these pairs (R2). This is Rosenstein1993, Eq. (13), without the factor 1/dt.
- E4. Estimate: lambda_1 = slope of the ordinary least-squares line through (i, S(i)), i = i_1 .. i_2, per sample and in natural logarithm. Rosenstein1993, Eqs. (12) and (13) and Figure 1. Divide by the sampling interval for a rate per unit time.

## Algorithm

- A1. Find b(a) for a = 0 .. L-1 by the exact search of `embedding`; ties go to the smallest index.
- A2. For i = 0 .. n compute d_a(i) for every a, then S(i) and c(i).
- A3. Fit E4 on the range given by the caller. The fit is a separate operation on the curve, so that another range needs no new search.

Output: the curve S(0) .. S(n), the counts c(0) .. c(n), the neighbours b(a) and, for a given range, lambda_1. The curve is always part of the result, because the source takes the linear region from it (Section 4).

Inputs: series, k, tau, w, n; for the fit i_1 and i_2. None has a default (R3, R4).

Input errors, raised before any work: every series error of the `embedding` spec with D141; k, tau or n below 1; w < 0; L < 2w + 2; for the fit, not 0 <= i_1 < i_2 <= n. Error during the run: c(i) = 0 for some i, for which S(i) does not exist. This happens for a series that repeats itself exactly, once a multiple of its period above w fits in the data (derived). A separation whose square loses digits counts as 0, with the limit of D142.

## Invariants

- I1. |a - b(a)| > w for every a. The set of pairs is the same for every i.
- I2. 1 <= c(i) <= L.
- I3. When c(i) = L for all i, the slope between two steps, (S(i') - S(i)) / (i' - i), is the mean over the pairs of ln(d_a(i') / d_a(i)) / (i' - i) (derived). This is Rosenstein1993, Eq. (23), exact here because the set is fixed.
- I4. Multiplying the series by 2^e leaves every b(a) and c(i) unchanged and adds e ln 2 to S(i), up to rounding; barring overflow and underflow (derived).
- I5. The result does not depend on the number of threads.

## Compute

- CPU only. One series is one job. The search is data-parallel over a; studies parallelise over series.
- Cost: k L^2 operations for the direct search and k n L for the curve. Memory: the series, one index and one distance per vector, and the curve.
- Element types binary64, double-double and arbitrary precision; narrower types are computed in binary64, as in D141.

## Oracle

- Analytic: s_i = 2^i and s_i = 2^-i, where every separation is multiplied by 2 or 1/2 at each step, so the slope is ln 2 or -ln 2 for every k, tau, w and range (derived). Logistic recursion x -> 4x(1-x), exponent ln 2.
- Tangent-map exponent of the same orbit for the Henon recursion and the standard map, by a verified variational method of the library.
- Rosenstein1993, Table I (expected values) and Tables II and III (the source's own estimates and errors).
- Independent (stage 04): a Python script with the SciPy k-d tree, written from this spec and not from the library code, on the same series passed through files.
- Program of the authors, offered with the article at physionet.org (stage 04, only with the owner's consent, R7).

## Acceptance criteria

Unless stated: binary64, tau = 1, w = 9. Ranges are given as i_1 to i_2. These are test settings, not recommendations.

1. s_i = 2^i and 2^-i, 60 samples, k = 1, 2, 3, tau = 2, w = 0 and 2, n = 10, range 0 to 10: |lambda_1 -+ ln 2| <= 16 eps. Drafting check: at most 3.5 eps.
2. Small case checked by hand: an integer series of at most 20 samples with a tie between neighbours and with at least one separation equal to 0. Every b(a) and c(i) equals the hand-derived one, S(i) within 4 eps.
3. On 300 seeded uniform samples, k = 1, 2, 3, tau = 1, 2, w = 0, 9, n = 6: b(a) and c(i) equal a direct evaluation of E1 to E3 in 256-bit arithmetic, S(i) and the slope within 1e-12. I1 to I3 hold.
4. Logistic recursion, start 0.3, N = 10^4, k = 1, 2, 3, n = 14, range 1 to 6: |lambda_1 - ln 2| <= 0.002. Drafting check: at most 0.0006 on 7 starts.
5. Henon recursion of criterion 4 of the `embedding` spec, N = 10^4, k = 2 and 3, n = 20, range 1 to 8: within 2% of the tangent-map exponent of the same samples. Drafting check: at most 0.8% on 8 orbits.
6. Regular orbits of the standard map, the three orbits and the observable of criterion 6 of the `lyap-wolf` spec, N = 10^4, k = 2, 3, 5, n = 100, range 0 to 100: |lambda_1| <= 1e-5. Drafting check: at most 6e-7.
7. Noise, 10^4 seeded uniform samples, k = 3, n = 14: range 0 to 3 gives a slope of at least 0.9, range 4 to 14 a slope of at most 0.01 in absolute value. Drafting check on 4 seeds: 1.03, and at most 0.0013. The test records that a rise at small i does not show chaos.
8. I4 with factors 2^-600, 2^-20, 2^20 and 2^600 on the series of criterion 5: identical b(a) and c(i), slope within 1e-12.
9. Every input error and the run error are raised, one test each; L = 2w + 2 is accepted, L = 2w + 1 is rejected.
10. Results with 1 and with 4 threads are bitwise identical.
11. The series of criterion 1 in binary64, double-double and arbitrary precision: slope within 16 eps of the respective type. A binary32 series gives the result of the same values in binary64.
12. Stage 04, independent oracle: series of criteria 4 to 7 plus the standard map at K = 2 and K = 10, k = 1, 2, 3, 5, w = 0, 9. Pass: identical c(i), S(i) within 1e-10 and slopes within 1e-10. Pairs may differ only where two candidate distances agree within 1e-12 relative; the oracle then continues with the pair of the library.
13. Stage 04, program of the authors (R7): the comparison is defined after its source has been read. Without consent this criterion is dropped and the report says so.
14. Stage 04, report only: (a) logistic and Henon recursion at N = 100, 200, 500 on 20 segments each, against Tables II and III of the source; (b) local slopes of S(i) for the standard map at K = 2 and 10 over N and k; (c) run time at N = 10^4.

## Limits to carry into study p4 (drafting checks)

Standard map, observable sin x + 0.6 cos x, start (0.3, 0.2), w = 9. Slopes are S(i+1) - S(i) divided by the tangent-map exponent.

- L1. K = 10 has no linear region. At N = 10^4, k = 3 the slopes are 0.93, 0.72, 0.42, 0.21, 0.07; at N = 10^6 they are 0.76, 0.95, 0.86, 0.56, 0.33. The exponent 1.62 multiplies a separation by 5 per step, so the pairs reach the size of the attractor after two or three steps.
- L2. K = 2 has a short one that depends on N and k: at k = 3 slopes 1.26, 1.13, 1.01, 0.90, 0.89 for N = 10^4, and 0.99, 1.15, 1.07, 1.02, 1.02, 0.99, 0.94 for N = 3 10^5.
- L3. The first (k-1) tau + 1 steps carry an artefact: y_{a+i} still shares samples with y_a, which the search has made close (derived). Noise with k = 8 gives a slope of 0.15 over the range 1 to 7. In L1 the whole rise lies inside or next to these steps, so at K = 10 this method alone does not separate chaos from noise.
- L4. Regular orbits give 0 to within 6e-7, much closer than `lyap-wolf` (2e-4).
- L5. Too small a dimension shows: Henon at k = 1 has no constant slope (0.40, 0.27, 0.33, 0.22, 0.31), as in the source, Table II (-53.3% at m = 1).
- L6. Short series, k = 2, 20 segments, N = 500: logistic at most 2% off (range 0 to 3), Henon -4.5% on average and at most 10% (range 0 to 6). The source gives -1.7% and -2.2% for one series each and does not state its ranges.

## Open points for the owner

- R1. Fixed set of pairs: neighbours are searched among the first M - n vectors, so all pairs are followed for all steps. The source searches all M vectors and averages over the pairs that remain; its Eq. (9) has the factor 1/(M - i). With a fixed set the curve cannot bend because pairs leave it (I3). Drafting check: at N = 10^4 the local slopes differ by at most 0.002 on the Henon recursion; at N = 100 the spread over segments is about the same for both. Proposal: accept.
- R2. Pairs with separation 0 are left out of the mean at that step, and the counts say how many are left. The source does not treat this case. `lyap-wolf` stops with an error instead, because there one zero ends the only trajectory. Proposal: accept.
- R3. No automatic fit range. The source chooses it by eye and names this as the cause of the scatter in its tables (Section 5.2, footnote 3). Study p4 must preregister a rule. Proposal: accept.
- R4. The window w is an input. The source takes the mean period, estimated from the power spectrum (Eq. (8), footnote 1). Proposal: accept.
- R5. Natural logarithm per sample, as in the rest of the library. Proposal: accept.
- R6. L1 and L3 mean that p4 must compare every estimate with noise of the same length, k and range, and may report "no linear region" as an outcome. Nothing to decide in this module.
- R7. The authors' program (one C file, 16.6 KB, on the same page as the article) can serve as a second comparison at stage 04, compiled outside the repository. Its terms have not been read. Proposal: decide at stage 04, before any download.

## Sources

Text in `data/literature/embedding/RosensteinM93.pdf` (open copy at physionet.org/content/lyapunov/1.0.0, downloaded 2026-12-24). It is the authors' manuscript dated 20 November 1992, not the printed article; equation and table numbers are those of the manuscript and have not been compared with the printed version.

- Rosenstein1993: Sections 1 to 6, Eqs. (3) to (13) and (22) to (25), Tables I to VII, Figure 1. Eqs. (8) to (13), the tables and Figure 1 were checked on the page images because the text layer loses symbols.

## Amendment D143 (2026-12-25)

From the findings of the independent review at stage 04 (`../../04-verify/output/lyap-rosenstein-verification.md`). E1 to E4, A1 to A3 and criteria 1 to 14 are unchanged.

- Element types of the fit (A3). The slope is computed in binary64 or wider for a curve of any real type, as D141 does for the series. A caller may pass a curve that does not come from this module.
- L3, correction. For the same samples in random order the rise ends at step (k-1) tau + 1, and at K = 10 the map still rises after it (report, criterion 14b). So a comparison from that step on tells the map from random order, but gives no exponent.

### Acceptance criteria (amendment)

- D143a. Integer curves whose differences leave their type (8, 32 and 64 bits, signed and unsigned) and a binary16 curve of 100 steps give the exact slope in binary64. A binary32 curve gives the result of the same values in binary64.
- D143b. A view gives the result of the same values in a vector, the input series is not changed, and an offset-indexed series or curve is an input error.
