# Spec: embedding

Library layer: TimeSeries (`_config/architecture.md`, "Module map"). Milestone M6 (`_config/build-order.md`, row "M6 P4"). Status: approved at the stage 01 checkpoint, 2026-12-24, with open points P1 to P4 settled as proposed. "Derived" marks a statement derived while drafting. "Drafting check" marks a throwaway numerical check in the session scratchpad: not a source, to be reproduced at stages 02 and 04.

## Scope

- Supports catalog rows L15 to L18 (`_config/catalogs/lyapunov.md`, section D). The module has no row of its own; section D names it as the supporting module.
- Prerequisites: none. The input is a finite scalar series; the module does not produce orbits.
- The module supplies three things: (a) delay vectors, (b) the nearest neighbour of each delay vector outside a temporal exclusion window, (c) the share of false nearest neighbours per embedding dimension, with the selected dimension.
- Not in scope: any exponent estimate (rows L15 to L18), noise models, non-uniform delays, multivariate series, circle-valued series, neighbours within a radius (P3), automatic choice of the delay (P1).

## Equations

Notation. Series s_0 .. s_{N-1}; delay tau >= 1 and exclusion window w >= 0, both integers in samples; embedding dimension k >= 1; ||.|| is the Euclidean norm.

- E1. Delay vector: y_i = (s_i, s_{i+tau}, ..., s_{i+(k-1)tau}), i = 0 .. N-1-(k-1)tau. For tau = 1 this is the vector of Spiewak2026, Eq. (1.2), with the delay-coordinate map of Section 1.4, p. 4. General tau: Tan2023, Eq. (13), p. 6, written there with backward delays. Both give the same set of vectors with reversed coordinates and shifted index (derived), so every distance is equal.
- E2. Nearest neighbour without a window: j(i) minimises ||y_i - y_j|| over j != i. Spiewak2026, Eq. (1.4), p. 4.
- E3. Temporal exclusion: pairs with |i - j| <= w are not used. BradleyKantz2015, Eq. (2), p. 5, keeps pairs with j < i - T in the correlation sum and attributes T to Theiler1986. Using the same window in E2 is our choice: Spiewak2026 has none. w = 0 gives E2 exactly.
- E4. False neighbour. With n = N - k tau vectors that have a next coordinate, D_i = |s_{i+k tau} - s_{j(i)+k tau}|, d_i = ||y_i - y_{j(i)}|| and R_A the standard deviation of the series with divisor N: the neighbour is false if D_i / d_i > R_tol or D_i / R_A > A_tol. Spiewak2026, Eq. (1.5), p. 5. For tau = 1 the source takes R_A over n + k = N samples, the whole series; for tau > 1 the n + k tau = N samples are again the whole series (derived).
- E5. Zero divisors: 0/0 = 0 and x/0 = +infinity for x > 0. Spiewak2026, footnote 2, p. 5.
- E6. Share and selection: F(k) = (number of false neighbours) / n; the selected dimension is the smallest k with F(k) < p. Spiewak2026, stopping rule (4'), p. 5.

What the literature guarantees, and what it does not:

- G1. The delay map of a typical observable embeds the whole phase space M for k > 2 dim M (Takens1981 and SauerYorkeCasdagli1991, as cited in Spiewak2026, Table 1, p. 4; the originals were not read).
- G2. For long series F(k) tends to 0 for k > dim M when R_tol is large (Spiewak2026, Theorem 1.2, p. 5), and to 1 for k < dim_H mu when correlations decay super-polynomially (Theorem 1.3, p. 6). The selected k therefore lies between dim_H mu and dim M + 1, which can be below the bound of G1.
- G3. Both theorems are limits in N. The choice of R_tol and A_tol for a finite series is left open by the source (Spiewak2026, Section 1.7, p. 7).
- G4. The theorems need a continuous observable on M. A coordinate wrapped modulo 2 pi is discontinuous there. The caller supplies a continuous one, such as a trigonometric polynomial of the angles (derived).

## Algorithm

Neighbour search:

1. Input: series, k, tau, w and the number L of leading vectors in use, L <= N - (k-1)tau. Vectors with index 0 .. L-1 are both queries and candidates. For the share of false neighbours L = N - k tau. The estimators of L15 to L18 need the same limit, so that a neighbour can be followed forward.
2. For each i return j(i) and d_i, the exact minimum over |i - j| > w. Ties go to the smallest j, so the result does not depend on search order or threads. (Spiewak2026, Remark 1.5, p. 6: the theorems allow any choice among ties.)
3. The search is exact. An approximate neighbour is not allowed.

Share of false neighbours: for k = 1 .. k_max do the search, apply E4 and E5, and return F(k) for every k (not only up to the selected one), together with the shares of the two conditions of E4 taken separately. Return the selected dimension by E6, or an explicit "none" when no k <= k_max passes. "None" is never replaced by k_max.

R_tol, A_tol, p, w, tau and k_max have no default: the caller gives them and the study preregisters them (G3).

Input errors, raised before any work: a non-finite sample; tau < 1, k < 1, w < 0; R_tol or A_tol not positive; p outside (0, 1); L < 2w + 2. With L >= 2w + 2 every vector has at least one admissible neighbour, because at most 2w + 1 indices are excluded (derived). A_tol = +infinity is allowed and switches the second condition off.

## Invariants

- I1. |i - j(i)| > w for every i.
- I2. d_i does not decrease when w grows, and does not decrease when k grows at fixed L (derived: a smaller candidate set; an added non-negative term).
- I3. Multiplying the series by a power of two leaves j(i) and every F(k) unchanged bit for bit, barring overflow and underflow (derived: every quantity in E4 scales exactly).
- I4. 0 <= F(k) <= 1, and n F(k) is an integer.
- I5. If s_{i+k tau} is a function of y_i with Lipschitz constant Lambda and R_tol >= Lambda, the first condition of E4 marks no neighbour (derived).

## Compute

- CPU only. One series is one job; the queries are independent and may be split over threads. No GPU: the module follows a finished series and is not part of the orbit kernel.
- Direct search costs L^2 k operations: 10^8 distance evaluations for L = 10^4. If study p4 needs longer series, a faster exact search is a later change that must reproduce the same j(i).
- Memory: the series, one index and one distance per vector; no L x L matrix.
- Element types binary64, double-double and arbitrary precision, by type parameter.

## Oracle

- Analytic: the three series of criteria 3 to 5, with exact shares or proven bounds.
- Independent (stage 04): a Python script with the SciPy k-d tree, written from this spec and not from the library code, on the same series passed through files. It compares distances and shares. Indices are compared only where the minimum is unique.

## Acceptance criteria

Unless stated: binary64, tau = 1, w = 0, R_tol = 15, A_tol = 2. The two thresholds are test settings, not recommendations.

1. Delay vectors: for s_i = i, N = 20, k = 3, tau = 4 there are 12 vectors and y_i = (i, i+4, i+8). Pass: exact equality.
2. Neighbours: on 500 seeded uniform samples, k in {1, 2, 3}, w in {0, 1, 10}, j(i) and d_i equal a direct evaluation of E2 and E3 in 256-bit arithmetic: same j(i) for every i, d_i within 4 eps relative. I1 and I2 hold at every i. A constant series gives d_i = 0 and the smallest admissible j.
3. Periodic series 0, 0, 1 repeated q = 100 times plus one final 0 (N = 301). Pass: F(1) = 101/300 exactly (derived: index 0 and the second zero of each period are false by the tie rule and E5) and F(2) = 0.
4. Quadratic recursion s_{i+1} = 1 - 1.4 s_i^2 + 0.3 s_{i-1}, start (0.1, 0.1), 200 samples discarded, N = 10^4. The next value is a function of two past values with Lambda <= sqrt((2.8 S)^2 + 0.09), S = max |s_i| (derived). Pass: F(1) >= 0.5; F(k) = 0 for k = 2 .. 6; the largest D_i / d_i at k = 2 is <= Lambda (1 + 1e-6); selected dimension 2 at p = 0.01. Drafting check: F(1) = 0.7857, largest ratio 3.598.
5. Quasi-periodic series s_i = cos(omega i + 0.4), omega = 2 pi (sqrt 5 - 1)/2, N = 10^4, where s_{i+1} = 2 cos(omega) s_i - s_{i-1} and Lambda = sqrt(1 + 4 cos^2 omega) = 1.782 (derived). Pass: F(1) >= 0.9; F(k) = 0 for k = 2 .. 6 at R_tol = 2; the largest ratio at k = 2 is <= Lambda (1 + 1e-6). Drafting check: F(1) = 0.9934, ratio 1.7818.
6. Noise is not accepted: N = 10^4 seeded uniform samples. Pass: F(k) >= 0.1 for every k <= 6, and selection at p = 0.01 returns "none". With A_tol = +infinity, F(6) <= 0.01, so the second condition is what rejects noise. Drafting check at k = 6: 0.175 and 0.0002.
7. Chaotic standard map, K = 2, start (x, p) = (0.3, 0.2), N = 10^4, observable sin x + 0.6 cos x. Pass: F(1) >= 0.95 and F(5) <= 0.01. Drafting check: 0.9971 and 0.0008.
8. I3 with factors 2^-20 and 2^20 on the series of criterion 4: identical j(i) and F(k).
9. Every input error of the Algorithm section is raised, one test each. The boundary L = 2w + 2 is accepted and L = 2w + 1 is rejected.
10. Results with 1 thread and with 4 threads are bitwise identical.
11. The series of criterion 3 gives the same j(i) and F(k) in binary64, double-double and arbitrary precision.
12. Stage 04, independent oracle: series of criteria 4 to 7 plus the standard map at K = 10, k = 1 .. 6, w in {0, 20}. Pass: d_i within 1e-12 relative and identical F(k); a differing flag is allowed only where D_i / d_i or D_i / R_A is within 1e-10 relative of its threshold.
13. Stage 04, report only (no pass or fail): F(k) at N = 10^3, 10^4, 10^5 for K = 2 and K = 10, and the run time at N = 10^4.

## Limits to carry into study p4 (drafting checks)

- L1. At K = 10 with the observable of criterion 7, F(k) does not fall below 0.01 for k <= 6 even at N = 10^5: F(3) = 0.158, F(6) = 0.115. At K = 2 it reaches 0.0001 at k = 5. In strong chaos false nearest neighbours alone may not supply the dimension, so p4 must preregister k another way (for example k = 2 dim M + 1 by G1).
- L2. The wrapped coordinate x itself, K = 10, N = 10^4: F(2) = 0.022, although x_{i+1} = 2 x_i - x_{i-1} + K sin x_i holds exactly on the lifted orbit (derived from the map). The cut of G4 is the cause: with the difference D_i taken on the circle the share is 0.

## Open points for the owner

- P1. Delay by mutual information is left out. Drafting check: with an equal-width histogram of 8, 16 or 32 bins, the first local minimum for a pure sine of period 40.6 falls at delay 6, 7 and 6 instead of near 10, the quarter period, and is the same at N = 10^4 and 10^5. Tan2023, p. 8, also warns that a clear minimum need not exist. FraserSwinney1986 was not read. Proposal: tau is an input; for maps the study uses tau = 1, as our own choice with no source. A mutual-information function is added by amendment if p4 includes a flow.
- P2. The four original papers (SauerYorkeCasdagli1991, KennelBrownAbarbanel1992, FraserSwinney1986, Theiler1986) were not read. Proposal: go on with the recent sources and check the spec against the originals when their texts are in `data/literature/embedding/`.
- P3. Neighbours within a radius (expected for L16 and L18) are left to those modules, because their source papers have not been read. Proposal: accept.
- P4. The exclusion window is applied inside the false-neighbour test (E3), which the source does not do. Proposal: accept; w = 0 recovers the source.

## Sources

Texts in `data/literature/embedding/`, read in the parts named here:

- Spiewak2026 (arXiv:2611.18087 v2, preprint): Section 1.4 with Eqs. (1.4), (1.5), footnote 2 and rule (4'); Theorems 1.2 and 1.3; Table 1; Remark 1.5; Section 1.7. Proofs not checked.
- BradleyKantz2015 (arXiv:1503.07493 v1): Section II.A, Eq. (2) and the text on T.
- Tan2023 (arXiv:2302.03447 v1): Eq. (13); Section VI, "Autocorrelation and Minimum Mutual Information".

Cited through these, not read: Takens1981, SauerYorkeCasdagli1991, KennelBrownAbarbanel1992 (origin of the false-neighbour test, as cited in Spiewak2026), FraserSwinney1986, Theiler1986.

## Amendment D141 (2026-12-24)

From the findings of the independent review at stage 04 (`../../04-verify/output/embedding-verification.md`). Equations, thresholds and criteria 1 to 13 are unchanged.

- Range. The search runs on the series divided by the power of two that brings its largest absolute value into [1, 2); returned distances are scaled back. By I3 no neighbour and no share changes. The exception for overflow and underflow in I3 now concerns only differences more than about 1e162 times smaller than the largest sample in binary64, which count as 0. A distance above the largest number of the element type is an input error.
- Element types. A series narrower than binary64 is computed in binary64. Integers above 2^53 are rounded to binary64.
- Ties (Algorithm, neighbour search, item 2) are between equal computed squared distances. Two distances that are equal in exact arithmetic can differ in the last bit.
- Further input errors: an empty series; a series whose first index is not the usual one; k, tau, w, L or k_max too large for the series, whatever the size or signedness of the integer. For k = 1 the delay has no effect and any tau >= 1 is accepted.

### Acceptance criteria (amendment)

- D141a. On a 400-sample sum of two cosines, F(k) for k = 1 to 3 equals a direct 256-bit evaluation of E3 and E4 exactly, for (tau, w) = (3, 0), (1, 20), (3, 20), and differs from the result at (1, 0).
- D141b. Both limits are strict: on s_i = 2^i every ratio is exactly 2, so R_tol = 2 gives share 0 and the next smaller number gives 1; on the series of criterion 3, p = 101/300 selects nothing at k_max = 1 and the next larger number selects 1.
- D141c. Factors 2^-900, 2^-600, 2^600 and 2^1000 on 1000 uniform samples: same indices and shares, distances scaled exactly. Binary16 and binary32 series give the result of the same values in binary64.
- D141d. Unsigned arguments give the same result as signed ones; every further input error above is raised, with arguments up to the largest signed and unsigned 64-bit integer.
