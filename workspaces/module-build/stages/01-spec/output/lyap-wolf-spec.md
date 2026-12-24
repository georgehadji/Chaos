# Spec: lyap-wolf

Library layer: TimeSeries (`_config/architecture.md`, "Module map"). Milestone M6 (`_config/build-order.md`, row "M6 P4"). Status: approved at the stage 01 checkpoint, 2026-12-24, with open points W1 to W6 settled as proposed. "Derived" marks a statement derived while drafting. "Drafting check" marks a throwaway numerical check in the session scratchpad: not a source, to be reproduced at stages 02 and 04.

## Scope

- Catalog row L15 (`_config/catalogs/lyapunov.md`): largest exponent lambda_1 of a scalar series by the fixed evolution time program of Wolf1985.
- Prerequisites: `embedding` (verified), for the delay vectors. Its neighbour search has no lower distance limit, so the first pair here (A2) is a search of its own.
- Not in scope: the sum lambda_1 + lambda_2 (W1), the variable evolution time and interactive programs, filtering, choice of delay or dimension.

## Equations

Notation. Series s_0 .. s_{N-1}; dimension k, delay tau, delay vectors y_i as in E1 of the `embedding` spec; evolution time E >= 1 and exclusion window w >= 0 in samples; distance limits 0 <= d_min < d_max; first angle limit theta_0. ||.|| is the Euclidean norm.

- E1. Usable vectors: i = 0 .. L-1 with L = N - (k-1)tau - E, so that every usable vector can be evolved E samples (derived). The source uses N - k tau - E vectors (Appendix B, "useful size of datafile"), which leaves out tau vectors that can also be evolved.
- E2. One step. A pair (i, j) has initial separation d = ||y_i - y_j|| and evolved separation d' = ||y_{i+E} - y_{j+E}||. Its growth is g = ln(d'/d). Wolf1985, Section 5.1.
- E3. Estimate after M steps: lambda_1 = (1/(M E)) (g_1 + ... + g_M). Wolf1985, Eq. (9), with natural instead of base 2 logarithm and time counted in samples (W4). Divide by ln 2 and by the sampling interval for the source's bits per second.
- E4. Orientation change between the evolved separation v = y_{i+E} - y_{j+E} and a candidate separation u = y_{i+E} - y_m: theta = arccos(|u . v| / (||u|| ||v||)), in [0, pi/2]. The absolute value makes u and -u equivalent. Wolf1985, Appendix B (listing, "angular change old to new vector"). For k = 1, theta = 0 by definition (derived).

## Algorithm

- A1. Fiducial index i = 0.
- A2. First partner: the j in 0 .. L-1 with |i - j| > w, d >= d_min and d > 0 that has the smallest d. Wolf1985, Appendix B. There is no upper limit here, as in the source.
- A3. Step: evaluate E2, record it, set i to i + E. Stop when i >= L.
- A4. Replacement. Candidates: m in 0 .. L-1 with |i - m| > w, ||u|| >= d_min and ||u|| > 0. For the angle limits theta_0, 2 theta_0, 4 theta_0, ... below pi, and for each of them for z = 1, 2, 3, 4, 5: among the candidates with ||u|| <= z d_max take the smallest theta; if it is below the angle limit, accept that candidate and go to A3. Wolf1985, Appendix B (text and listing: the distance is relaxed first, up to 5 d_max, then the angle limit is doubled and the distance reset).
- A5. No candidate accepted: the pair is kept, j becomes j + E, and its separation is the evolved one. Wolf1985, Section 5.1 and Appendix B. If j + E >= L the kept pair cannot be evolved, and the run stops there (W3).
- A6. Ties in theta go to the smaller distance, then to the smaller index (W3). Ties in A2 go to the smaller index.

Output: lambda_1; the number of steps M; for every step i, j, d, g and how the pair was obtained (first, accepted within d_max and theta_0, accepted after relaxing, kept); and whether the run ended early by A5. The per-step values give the running estimate, which the source asks the user to inspect for stationarity (Sections 6.1 and 6.2).

Inputs: series, k, tau, E, w, d_min, d_max in the units of the series, theta_0. No default except theta_0 = 0.3 rad (W5).

Input errors, raised before any work: every series error of the `embedding` spec; k, tau or E below 1; w < 0; not 0 <= d_min < d_max; theta_0 outside (0, pi/2]; L < 1; no admissible first partner. Error during the run: an evolved separation d' = 0, for which g does not exist. The message says that the series does not resolve the separation (W3).

Differences from the listing of the source, all intended:

- D1. w is an input. The source leaves out |i - m| < 10, which is w = 9 (W2).
- D2. d = 0 is never accepted. The source accepts it when d_min = 0 and then divides by zero (derived).
- D3. The source lets a kept pair run past the usable range, and after repeated keeping past the end of the file (derived from the index limits; seen in the drafting check below). A5 stops instead.
- D4. Among equal angles the source keeps the last index. For k = 1 every angle is equal, so the source would take an arbitrary partner inside the limit; A6 takes the nearest.

Drafting check against the source itself: the listing was typed from the page images, compiled with GNU Fortran 16.2.0 in 64-bit reals and run on 14 cases (Henon recursion, standard map at K = 2 and 10, noise; 128 or 3000 samples; k = 2, 3, 5; E = 1, 4). With w = 9 and the source's number of vectors, a prototype of A1 to A6 chose the same pair at every step in 13 cases, with the same exponent to 6 decimals. In the other one (K = 10, k = 5, d_max = 0.01 R) all 1663 steps agree up to the point where A5 stops; the source goes on with numbers read past the end of the series (D3). In 32-bit reals, as in 1985, six of the 14 cases take other pairs at some step, and the exponent changes by up to 0.005.

## Invariants

- I1. |i - j| > w and d >= d_min, d > 0 at every step whose pair is not a kept one. A kept pair has the same index difference as before.
- I2. The number of steps is ceil(L/E) unless the run ended early (derived).
- I3. Along a run of kept pairs the growths add up to ln(last d' / first d) (derived).
- I4. Multiplying the series, d_min and d_max by the same power of two leaves every index and every growth unchanged bit for bit (derived), barring overflow and underflow.
- I5. The result does not depend on the number of threads.

## Compute

- CPU only. One series is one job. The steps are sequential; the candidate search inside a step may be split. Studies parallelise over series.
- Cost: about k L^2 / E operations by direct search. Drafting check: 10^4 steps on 10^4 vectors are 10^8 distances, as in the `embedding` search.
- Memory: the series and M step records.
- Element types binary64, double-double and arbitrary precision; narrower types are computed in binary64, as in D141.

## Oracle

- Analytic: s_i = 2^i and s_i = 2^-i, exponents ln 2 and -ln 2 for every k, tau, E and every choice of partners (derived: all separations scale by 2^E or 2^-E). Logistic recursion x -> 4x(1-x), exponent ln 2.
- Tangent-map exponent of the same orbit for the Henon recursion and the standard map, by a verified variational method of the library.
- Wolf1985, Table I: Henon map 0.603 bits per iteration, that is 0.418.
- The program of the source (stage 04): the listing of Appendix B, compiled outside the repository. Its text is copyrighted and is not added to the repository.
- Independent (stage 04): a Python script written from this spec, not from the library code. It compares every step (i, j, d, g) on the same series passed through files.

## Acceptance criteria

Unless stated: binary64, tau = 1, w = 9, d_min = 0, d_max = 0.05 R, theta_0 = 0.3, with R the range (max minus min) of the series. These are test settings, not recommendations.

1. s_i = 2^i and 2^-i, 60 samples, k = 1, 2, 3, tau = 2, E = 1 and 3, w = 2: |lambda_1 -+ ln 2| <= 4 eps, both with a d_max that accepts every candidate and with one that accepts none (every pair after the first is kept, and the run ends early by A5). Drafting check: at most 1 eps ln 2.
2. Small case checked by hand: a series of at most 30 samples where each branch occurs at least once (accepted, accepted after relaxing the distance, accepted after relaxing the angle, kept). Every step record equals the hand-derived one.
3. On 300 seeded uniform samples, k = 1, 2, 3, E = 1, 2, w = 0, 9: every step equals a direct evaluation of A1 to A6 in 256-bit arithmetic: same i, j and branch, d and g within 1e-12 relative or absolute. I1 to I3 hold.
4. Logistic recursion, start 0.3, N = 10^4, k = 1, E = 1 and 2: |lambda_1 - ln 2| <= 0.005. Drafting check: differences 0.0001 and 0.0002.
5. Henon recursion of criterion 4 of the `embedding` spec, N = 10^4, k = 2 and 3, E = 1: within 5% of the tangent-map exponent. Drafting check: at most 1.7% on 8 segments, exponent 0.419.
6. Regular orbits of the standard map, start (x, p) = (pi + 1, 0) at K = 0.5 and 1 and (pi + 0.3, 0) at K = 2, observable sin x + 0.6 cos x, N = 10^4, k = 2, 3, 5, E = 1, 4: |lambda_1| <= 0.001. Drafting check: at most 0.0002.
7. Noise is not zero: 10^4 seeded uniform samples, k = 3, E = 1 give lambda_1 >= 1. Drafting check: 1.32. The test records that a positive value alone does not show chaos.
8. I4 with factors 2^-20 and 2^20 on the series of criterion 5: identical step records apart from the scaled distances.
9. Every input error and the run error (evolved separation 0) is raised, one test each.
10. Results with 1 and with 4 threads are bitwise identical.
11. The series of criterion 1 in binary64, double-double and arbitrary precision: lambda_1 within 4 eps of the respective type.
12. Stage 04, independent oracle: series of criteria 4 to 7 plus the standard map at K = 2 and K = 10, k = 1, 2, 3, 5, E = 1, 4, w = 0, 9. Pass: same i, j and branch at every step, g within 1e-10 absolute. A first difference is allowed only where two angles agree within 1e-7 rad or a value lies within 1e-10 relative of its limit; the steps after it are then not compared.
13. Stage 04, program of the source in 64-bit reals, k >= 2, w = 9, E and d_max as in criterion 12, a small positive d_min, the library run on the series without its last tau samples (this gives both the same L): same i and j at every step up to an early end by A5, growths within 1e-10. The exception for near ties of criterion 12 applies.
14. Stage 04, report only: (a) Henon recursion with 128 samples, 20 segments, against the 5% that Wolf1985, Section 8, states for 128 points; (b) lambda_1 of the standard map at K = 2 and 10 over N, k, E and d_max; (c) run time at N = 10^4.

## Limits to carry into study p4 (drafting checks)

Standard map, observable sin x + 0.6 cos x, E = 1, one orbit per K unless stated.

- L1. K = 2, k = 3, N = 10^4: too high by 16 to 19% on each of 6 orbits (for example 0.543 against 0.469). At k = 5 one orbit gives 0.452, or 0.347 with d_max = 0.01 R.
- L2. K = 10, tangent-map exponent about 1.63. At N = 10^4, k = 3 the estimate goes from 1.31 to 1.65 as d_max goes from 0.1 R to 0.01 R; at k = 5 it is 0.50 to 0.90, and at d_max = 0.05 R 98% of the replacements needed relaxed limits. The estimate has no plateau there.
- L3. It falls with E in strong chaos: K = 10, k = 3 gives 1.41, 0.96, 0.57 for E = 1, 2, 4. Separations reach the size of the attractor.
- L4. Regular orbits come out as 0 within 0.0002, but noise comes out as 1.3. The method separates regular from irregular, not chaos from noise.
- L5. With 128 samples of the Henon recursion single segments miss the exponent by up to 17%, and 10 of 20 are within the 5% stated in the source, which does not give its settings.

## Open points for the owner

- W1. Only lambda_1. The source prints no program for lambda_1 + lambda_2 and describes it in outline (Appendix B). Row L15 would become verified with the qualifier "lambda_1 only". Proposal: accept.
- W2. The exclusion window w is an input, as in `embedding`; w = 9 gives the source. Proposal: accept.
- W3. Three rules the source does not have: ties in angle go to the nearest candidate; a kept pair that reaches the end of the data stops the run, and the output says so; an evolved separation of exactly 0 is an error. Proposal: accept.
- W4. Natural logarithm per sample, as in the rest of the library, not bits per second. Proposal: accept.
- W5. theta_0 = 0.3 rad is a default, because the source fixes it at 0.2 or 0.3 and does not count it as a free parameter (Appendix B). The factor 5 is fixed as in the source. All other parameters have no default. Proposal: accept.
- W6. L1 to L4 mean that p4 cannot take one setting and report one number. Proposal: p4 preregisters a grid of k, E and d_max and a stationarity rule. Nothing to decide in this module.

## Sources

Text in `data/literature/embedding/hal-01654059.pdf` (open copy at hal.science, downloaded 2026-12-24):

- Wolf1985: Section 5.1 with Eq. (9); Section 5.2 in outline; Sections 6.1 to 6.4 (6.4 in part); Sections 7.1, 7.2 and 7.4 in part; Section 8; Table I; Appendix B with the listing, whose replacement part was checked on the page images because the text layer has scan errors.

## Amendment D142 (2026-12-24)

From the findings of the independent review at stage 04 (`../../04-verify/output/lyap-wolf-verification.md`). E1 to E4, A1 to A6 and criteria 1 to 14 are unchanged.

- Ties in theta (A6). Candidates are ordered by the squared cosine (u . v)^2 / ||u||^2, computed as one rounded quotient. Equal angles are recognised as equal when the squares are exact, for example for a series of small integers. In other series two angles that are equal in exact arithmetic can still differ in the last bit, and then the computed smaller one is taken.
- Range. The search runs on the series divided by the power of two of D141. A separation below sqrt(realmin / eps) of that scale, about 1e-146 in binary64, counts as 0, because its square loses digits: it is not used as a partner, and an evolved separation that small is the run error of the Algorithm section.
- theta_0. Its upper limit is pi/2 rounded to the type of the argument. A theta_0 that becomes 0 in the type of the computation is an input error.
- Further error, raised after the run: a distance above the largest number of the element type.
- D5, a further difference from the listing: among equal distances of the first partner the source keeps the last index, A2 the smallest.

### Acceptance criteria (amendment)

- D142a. On a 60-sample integer series where two candidates have the same squared cosine 49/51 at distances 5 and 6, the nearer one is taken, and all steps equal the 256-bit evaluation.
- D142b. theta_0 = 0.1, 1.0 and pi/2 give the steps of the 256-bit evaluation and three different exponents; pi/2 is accepted in binary16, binary32, double-double and arbitrary precision; the next larger binary64 number and 1e-400 are input errors; the angle limit is strict.
- D142c. On the series 3, 2, 4, 5, 8, 0, 8, 2 with k = 1, w = 0, d_max = 2, d_min = 0 and 1, all pairs, distances and branches equal the hand-derived ones. The case has ties in distance, a distance equal to d_min, one equal to d_max, and a first partner at |i - j| = w + 1.
- D142d. s_i = 2^i with 540 samples gives ln 2 within 4 eps; s_i = 2^-i with 600 samples is an error in binary64; the first gives ln 2 in arbitrary precision too.
