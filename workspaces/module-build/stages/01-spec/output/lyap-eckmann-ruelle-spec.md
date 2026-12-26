# Spec: lyap-eckmann-ruelle

Library layer: TimeSeries (`_config/architecture.md`, "Module map"). Milestone M6 (`_config/build-order.md`, row "M6 P4"). Status: approved at the stage 01 checkpoint, 2026-12-26, with open points J1 to J8 settled as proposed. "Derived" marks a statement derived while drafting. "Drafting check" marks a throwaway numerical check in the session scratchpad: not a source, to be reproduced at stages 02 and 04.

## Scope

- Catalog row L16 (`_config/catalogs/lyapunov.md`): several exponents of a scalar series from linear fits of the dynamics around each delay vector and a QR recursion over the fitted matrices, the method of Eckmann1986, proposed in Section V.D of EckmannRuelle1985.
- Prerequisite: `embedding` (verified), for the delay vectors and the temporal window.
- Not in scope: choice of dimension, delay, window and number of neighbours; loops over them (one call per setting); any rule that marks an exponent as spurious; vector-valued series.

## Equations

Notation. Series s_0 .. s_{N-1}; matrix dimension d >= 1, delay tau >= 1, window w >= 0, number of neighbours q >= d. Reduced vector z_a = (s_a, s_{a+tau}, .., s_{a+(d-1)tau}). Eckmann1986 writes d_M, m, x_i and T_i for d, tau, z_a and T_a, counts from 1, and uses tau for the sampling time, which is 1 here.

- E1. Distance of two vectors: D(a, b) = max of |s_{a+j} - s_{b+j}| over ALL j = 0 .. (d-1)tau, not only the multiples of tau. Eckmann1986, Eqs. (1), (3) and (5), with the embedding dimension d_E = (d-1)tau + 1, and the text after Eq. (7): "the distance measurements are still based on d_E".
- E2. Vectors: a = 0 .. L-1 with L = N - d tau, so that s_{a+d tau} exists. Reference vectors: a = 0, tau, 2 tau, .. below L; K = ceil(L / tau) of them.
- E3. Neighbours of the reference a: r_a is the q-th smallest value of D(a, b) over the b in 0 .. L-1 with |a - b| > w and D(a, b) > 0; U_a is the set of all such b with D(a, b) <= r_a. So |U_a| >= q, and more than q only when distances are equal. Eckmann1986, Eq. (2) and the text on the choice of r_i; the exact rule is ours (J1, J2).
- E4. Fit: the row vector alpha_a of length d minimises the sum over b in U_a of (sum_{k=0}^{d-1} alpha_k (s_{b+k tau} - s_{a+k tau}) - (s_{b+d tau} - s_{a+d tau}))^2. There is no constant term. Eckmann1986, unnumbered equation after the matrix form of T_i. When the minimum is not unique, alpha_a is the minimiser of least Euclidean norm (J3).
- E5. Matrix T_a: companion form, ones on the superdiagonal, last row alpha_a, zeros elsewhere. Eckmann1986, Eq. (7) and the matrix after it.
- E6. Recursion: Q_0 = 1; T_{t tau} Q_t = Q_{t+1} R_{t+1} for t = 0 .. K-1, with Q orthogonal and R upper triangular with diagonal >= 0. Eckmann1986, Eq. (8).
- E7. Exponents: lambda_j = (1 / (c_j tau)) times the sum of ln (R_t)_jj over the c_j steps where (R_t)_jj is not zero, j = 1 .. d; per sample, natural logarithm, in the order of the recursion. Without zeros c_j = K, which is the unnumbered equation after Eq. (8) of Eckmann1986. (That equation prints the index of R from 0 to K-1, while Eq. (8) starts R at 1; the K matrices are the same.) Leaving out zeros is ours (J4).
- E8. Fit residual of the reference a: rho_a = square root of the mean over U_a of the squared bracket of E4 at alpha_a. EckmannRuelle1985, Section V.D, asks to monitor "how good a linear fit is obtained"; this measure is ours (J5).

## Algorithm

- A1. For every reference vector find r_a and U_a by a direct search over b.
- A2. Solve E4 by an orthogonal factorisation with column pivoting. Numerical rank: the number of diagonal entries of the triangular factor above max(|U_a|, d) eps times the largest one, with eps the unit 2^-52 or that of the type. Below rank d, take the solution of least norm of the truncated system.
- A3. Run E6 in the order of the series. A diagonal entry counts as zero when it is not above d eps times the Frobenius norm of T_a.
- A4. Accumulate the logarithms with the compensated sum of the library.

Output: the d exponents; the counts c_j; and per reference vector r_a, rho_a and the rank of the fit.

Inputs: series, d, tau, w, q. None has a default (J6).

Input errors, raised before any work: every series error of the `embedding` spec with D141; d or tau below 1; w < 0; q < d; L < 2w + 1 + q. Errors during the run: a reference has fewer than q neighbours at a distance above 0 (constant or periodic series); c_j = 0 for some j.

## Invariants

- I1. |a - b| > w and 0 < D(a, b) <= r_a for every b in U_a; r_a does not shrink when q or w grows.
- I2. |det T_a| = |alpha_{a,0}|, so if no diagonal entry is left out, the sum of the exponents is the mean of ln |alpha_{a,0}| divided by tau (derived).
- I3. Multiplying the series by 2^e leaves exponents, counts and ranks unchanged and multiplies r_a and rho_a by 2^e, bit for bit, barring overflow and underflow (derived). Adding a constant leaves them unchanged up to rounding of the samples.
- I4. The result does not depend on the number of threads.
- I5. If the series obeys an exact linear recursion of order d and the fits have full rank, every T_a is its companion matrix (derived).

## Compute

- CPU only. One series is one job. Search and fits are data-parallel over the reference vectors; the recursion E6 is sequential and cheap.
- Cost: K L ((d-1)tau + 1) for the search, K q d^2 for the fits, K d^3 for the recursion. Memory: the series and d + 3 numbers per reference vector.
- Element types binary64, double-double and arbitrary precision; narrower types are computed in binary64, as in D141.

## Oracle

- Analytic: s_i = 2^i + 3^i, where every T_a is the companion matrix of x^2 - 5x + 6 (I5), so the result equals E6 and E7 run on that matrix. s_i = 2^i with d >= 2, where every fit has rank 1 and alpha = 2^d v / |v|^2 with v = (1, 2, .., 2^{d-1}) (derived), a test of the least-norm rule. Logistic recursion, exponent ln 2.
- Tangent-map exponents of the same orbit for the Henon recursion, by a verified variational method of the library; their sum is ln 0.3.
- Published: Figure 2 of Eckmann1986 (Lorenz equations, sigma = 16, b = 4, r = 45.92, sampling time 0.03, 64000 points): the two largest exponents agree with the known non-negative ones from embedding dimension 5 on. Values can only be read off the plot.
- Independent (stage 04): a Python script with the SciPy k-d tree and SciPy QR, written from this spec and not from the library code, on the same series passed through files.

## Acceptance criteria

Unless stated: binary64, tau = 1, w = 9. These are test settings, not recommendations.

1. s_i = 2^i + 3^i, i = 0 .. 31, d = 2, q = 5, w = 0: exponents within 1e-9 of the recursion on the exact matrix. Drafting check: 7e-12.
2. s_i = 2^i and 2^-i, 60 samples, w = 0, q = d + 2: for d = 1 the exponent is within 1e-14 of ln 2 and -ln 2. For s_i = 2^i, d = 2 and 3: every rank is 1 and the exponents agree within 1e-12 with the recursion on the exact alpha; their sums are ln(4/5) and ln(8/21).
3. Small case checked by hand: an integer series of at most 20 samples with equal distances at rank q, a vector at distance 0, and d = 2, tau = 2, where a vector is excluded only by a sample that is not a multiple of tau. U_a, r_a and alpha_a equal the hand-derived ones, the reals within 1e-13.
4. On 300 seeded uniform samples, d = 1, 2, 3, tau = 1, 2, w = 0, 9: r_a equals a direct evaluation of E3 exactly, rho_a and the exponents a direct evaluation of E4 to E8 in 256-bit arithmetic within 1e-9. I1 and I2 hold, I2 within 1e-10.
5. Logistic recursion, start 0.3, N = 10^4, d = 1, q = 20: within 0.005 of ln 2. d = 2, q = 20: the smaller exponent within 0.015 of ln 2 and the larger within 0.015 of 2 ln 2. The second part records the spurious exponent that Eckmann1986 derives in Section IV. Drafting check on 7 starts: at most 0.0012, 0.0047 and 0.0029.
6. Henon recursion of criterion 4 of the `embedding` spec, N = 10^4, against the tangent-map exponents of the same samples: d = 2, q = 5: the first within 1%, the second within 6%; d = 3, q = 7: the second within 2%, the third within 2%, and the first, which is spurious, between 0.7 and 0.9. Drafting check on 8 orbits: 0.24%, 4.2%, 0.7%, 0.5%, and 0.785 to 0.811.
7. Regular orbits of the standard map, the three orbits and the observable of criterion 6 of the `lyap-wolf` spec, N = 10^4, d = 2, 3, 4, q = d + 4: the largest exponent at most 0.002 in absolute value. Drafting check: at most 3.6e-4.
8. Noise, 10^4 seeded uniform samples, d = 2, q = 5 and d = 3, q = 7: the largest exponent is above 1 and the median of rho_a is above 0.5 standard deviations of the series; for the series of criterion 6 that median is below 1e-4. The test records that noise gives large positive exponents and that the residual shows it. Drafting check on 3 seeds: exponents 2.86 to 2.89 and 1.51 to 1.52, residual 0.9; Henon at most 4e-6.
9. Rounded data: the series trunc(5000 (1 - 2x)) of the logistic recursion, d = 2, q = 20, w = 0: some c_j is below K, and the first exponent is within 0.02 of ln 2. Drafting check on 4 starts: within 0.0016.
10. I3 with factors 2^-300, 2^-20, 2^20 and 2^300 on the series of criterion 6: bitwise.
11. Every input error and both kinds of run error are raised, one test each; L = 2w + 1 + q is accepted, one less is rejected.
12. Results with 1 and with 4 threads are bitwise identical.
13. Criterion 1 in double-double and arbitrary precision: within 1e-20. A binary32 series gives the result of the same values in binary64.
14. Stage 04, independent oracle: series of criteria 5 to 9 plus the standard map at K = 2 and K = 10, d = 1 to 5, tau = 1, 2, w = 0, 9, q = d + 4 and 20. Pass: r_a identical, ranks and c_j identical, exponents within 1e-6 when all ranks are full. Cases with ranks below d or zeros left out are compared and reported, with a tolerance set at stage 04 before the comparison, because there rounding decides.
15. Stage 04, Figure 2 of Eckmann1986: x of the Lorenz equations at the parameters above, 64000 samples rounded to integers 0 .. 10000, w = 0, q = 2d, d = 5: the first exponent within 0.1 per unit time of the variational value of the same orbit, the second within 0.1 of 0. Drafting check: 1.493 and -0.015.
16. Stage 04, report only: (a) N = 100, 200, 500 on 20 segments of the logistic and Henon recursions, beside the three other estimators; (b) standard map at K = 2 and 10 over N and d, and the same samples in random order; (c) linear recursion with noise, as in D144; (d) run time at N = 10^4.

## Limits to carry into study p4 (drafting checks)

- L1. Spurious exponents can be larger than the true ones. When d exceeds the dimension of the system and the data are precise, curvature makes the fit solvable and multiples of the true exponent appear: logistic at d = 3 gives 2.08, 1.39, 0.69; Henon at d = 3 gives 0.79, 0.42, -1.63. So the largest output is not an estimate of lambda_1. Eckmann1986, Section IV and Figure 7, describes the same.
- L2. Precision of the data changes the result. The Lorenz series at d = 5 gives 1.49, -0.02, -6.5, .. when rounded to 1e-4 of its range, and 3.57, 1.44, 0.08, .. in full precision (w = 100). Data of a simulation are therefore a harder case than those of the paper.
- L3. Noise and random order give large positive exponents: uniform noise 2.9 at d = 2, 1.5 at d = 3, 0.66 at d = 5. A linear recursion with noise, phi = 0.99, gives 5.0, 1.8, 0.9, 0.6 for d = 1 to 4. A positive exponent alone is not evidence of chaos; the residual and a control series with the same correlations (D144) are needed.
- L4. Standard map, observable sin x + 0.6 cos x, w = 9, N = 10^4. K = 2 (tangent map 0.455): d = 4 gives 0.74, 0.41, -0.37, -0.90. K = 10 (tangent map 1.61): d = 3 gives 1.76, 0.37, -1.14 and d = 5 gives 1.02, 0.46, 0.06, -0.31, -0.98, with a residual near half a standard deviation. The value near the true one is not marked as such at K = 2, and no d is reliable at K = 10.
- L5. For a symplectic map the exponents come in pairs of opposite sign. At K = 2 and d = 4 the outputs do so roughly, spurious pair included, so pairing does not separate true from spurious.
- L6. Negative exponents are weakly determined: EckmannRuelle1985, Section V.D, expects only the positive ones with confidence. Henon at d = 2 gives the second one 3% to 4% too small.
- L7. Short series, w = 9, q = 5, 20 segments: Henon d = 2 at N = 100 is 3% low on average, 22% at worst; at N = 500, 0.6% and 10%. Logistic d = 1 at N = 500: 0.1% and 1.5%.

## Open points for the owner

- J1. The ball holds the q nearest vectors and all at the same distance. The source raises the radius through "a preselected sequence of possible values" until the number of neighbours exceeds min(2d, d + 4), without giving the sequence. Our rule is the limit of a fine sequence and needs no list of radii. Proposal: accept; q is an input, and q = min(2d, d + 4) + 1 is the value of the source.
- J2. Vectors at distance 0 are left out, because they add nothing to the fit but would fill the ball when the data are rounded. The source mentions a shell with a smallest radius (Section III(b)). The window w is not in the source, which notes that many neighbours lie on the same stretch of orbit; w = 0 reproduces it. Proposal: accept both.
- J3. A fit of low rank is solved with least norm and its rank is reported. The source enlarges the ball instead, and also says not to stop at a singular matrix. For exactly linear data no ball gives full rank. Proposal: least norm.
- J4. A diagonal entry equal to 0 is left out and counted, as separations of 0 are in `lyap-rosenstein` (R2) and `lyap-kantz` (K5). Without this, one matrix out of 10^4 turns an exponent into minus infinity; it happens for data rounded to 1e-4. The source does not treat the case. Proposal: accept.
- J5. Radius, residual and rank per reference are part of the result. The residual shows when the dynamics is not resolved, by noise or by too few points (L3, L4). Proposal: accept.
- J6. d, tau, w and q are inputs without defaults. Proposal: accept.
- J7. All exponents are returned, in the order of the recursion, none marked as spurious. The method gives no rule; study p4 must preregister one, or use only d equal to the known dimension. Proposal: accept.
- J8. All K matrices are used. The source allows fewer to save time. Proposal: accept.

## Sources

- Eckmann1986: Sections II to IV, Eqs. (1) to (8), Figures 2 to 7. Read on page images of the scan at the author's page, `https://www.ihes.fr/~ruelle/PUBLICATIONS/[86].pdf` (`data/literature/embedding/ruelle_86_eckmann1986.pdf`, downloaded 2026-12-26), pages 4971 to 4977. The Appendix was not used.
- EckmannRuelle1985: Section V.D, Eq. (5.15) and remarks (a) to (c), pages 651 and 652. Scan at the author's page, `https://www.ihes.fr/~ruelle/PUBLICATIONS/[81].pdf` (`data/literature/embedding/ruelle_81_eckmannruelle1985.pdf`, downloaded 2026-12-26). Page 652 was read on the image, page 651 by text recognition; the rest of the review was not read.

## Amendment D145 (2026-12-26)

From writing the tests at stage 02. E1 to E8 and criteria 1 to 16 are unchanged; A3 is replaced.

- A3, replaced. Run E6 in the order of the series. A diagonal entry counts as zero when it is not above max(|U_a|, d) eps times the larger of 1 and the Frobenius norm of T_a. Reason: for d = 1 the matrix is the fitted slope itself, so the old limit d eps |alpha| was never reached unless the slope was exactly 0, and a slope that is 0 in exact arithmetic but 1e-16 after rounding would add about -36 to the sum. For d >= 2 the norm is at least 1 already. The factor max(|U_a|, d) is the one of A2, because the rounding error of the fit grows with the number of neighbours.
- Consequence: a slope at or below about 1e-15 per tau samples is treated as 0, so an exponent below about -34 / tau per sample cannot be measured for d = 1.

## Amendment D163 (2026-12-26)

From stage 04 (`../../04-verify/output/lyap-eckmann-ruelle-verification.md`). E1 to E8, A1 to A4 and criteria 1 to 13, 15 and 16 are unchanged. The second sentence of I3, two limits and one part of criterion 14 are replaced.

- I3, second sentence, replaced. Adding a constant leaves the results unchanged up to rounding only when no two distances are equal. For rounded data many are equal in decimal, and after conversion to binary they differ in the last bit, by an amount that depends on the constant. The ties of E3, and with them U_a and the exponents, then change. Logistic recursion, N = 2000, d = 2, q = 6, rounded to one digit: 0.544, -0.959; after adding 1: 0.392, -0.493. Integers in units of the rounding step keep equal distances equal.
- L3, first two sentences, replaced. Noise and random order give large positive exponents when q is small. The value falls as q grows and becomes negative: uniform noise at d = 2, N = 10^4, w = 9 gives 2.65 at q = 6, 0.73 at q = 50, -0.08 at q = 200 and -0.56 at q = 1000; the linear recursion with phi = 0.99 gives 1.51 at q = 6 and -0.01 at q = 100. So a positive exponent is not evidence of chaos, and its absence is not evidence against noise. The need for the residual and for a control series stays.
- L3, L4 and L7, numbers: the drafting checks do not state all their settings, and some were not reproduced. The tables of the verification report replace them.
- Consequence in D145, made precise: for d = 1 the smallest measurable exponent is ln(max(|U_a|, d) eps) / tau, about -34 / tau for few neighbours and -29 / tau for 1000.
- Criterion 14, cases of full rank with nothing left out, replaced. Radii, ranks and counts identical. Exponents within 1e-6 of the oracle in binary64; where this fails, the module in double-double within 1e-6 of an independent evaluation in at least 80 decimal digits. Reason: on regular orbits at d = 4 and 5 the fits are nearly singular, and both binary64 programs are up to 4e-4 from the exact value. This text was written after the results were known: 274 cases pass the first part and the other 26 the second.
- Criterion 14, other cases: no limit is changed. 6 of 60 exceed the 0.01 set before the comparison, and this stays as reported.
- New criterion 17, from stages 03 and 04. (a) Series 0, 1e-160, 3e-160, 7e-160, 1 with d = 1, w = 0, q = 1: count 4 and exponent (3 ln 2 + ln 2.5e159) / 4 within 1e-12. (b) 40 samples of size 1e-200 followed by 1, d = 1, w = 0, q = 4: the residual of each of the first 30 references agrees with arbitrary precision within a relative 1e-9. (c) Rank limit of A2, d = 2, |U_a| = 100, ratio r of the two diagonal entries: rank 1 for 2 eps < r < 100 eps and rank 2 for 100 eps < r < 10^4 eps. (d) A series whose radii exceed the largest number of the type raises an error.
