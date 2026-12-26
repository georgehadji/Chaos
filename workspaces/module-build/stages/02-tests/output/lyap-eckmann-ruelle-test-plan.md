# Test plan: lyap-eckmann-ruelle

Suite: `test/lyap-eckmann-ruelle/runtests.jl`, 208 assertions (202 before Amendment D163). Spec: `../../01-spec/output/lyap-eckmann-ruelle-spec.md`. Seed: `_config/numerics-defaults.toml`, key `seed`.

## Criterion to test

| Criterion | Test (testset) | Checks |
|-----------|----------------|--------|
| 1 | "AC1 exact linear recursion" | exponents against the exact matrix within 1e-9; counts and ranks; rank 2 for a second direction 1e-10 times weaker |
| 2 | "AC2 geometric series, fits of rank 1" | ln 2 and -ln 2 for d = 1; ranks, exponents and sums for d = 2, 3 |
| 3 | "AC3 cases worked out by hand" | radius, rank, count, residual and exponents of the four cases below |
| 4 | "AC4 equal to the direct evaluation" | 12 cases against a 256-bit evaluation of E1 to E8; I1, I2 |
| 5 | "AC5 logistic recursion" | ln 2 at d = 1; ln 2 and the spurious 2 ln 2 at d = 2 |
| 6 | "AC6 Henon recursion" | d = 2 and 3 against the tangent exponents; the spurious one in its interval |
| 7 | "AC7 regular orbits of the standard map" | 9 cases, absolute value at most 0.002 |
| 8 | "AC8 noise gives positive exponents and a large residual" | exponent above 1, residual above 0.5 standard deviations; the Henon part is in "AC6" |
| 9 | "AC9 rounded data" | a count below K; ln 2 within 0.02 |
| 10 | "AC10 scaling by a power of two" | I3 bitwise with 2^-300, 2^-20, 2^20, 2^300, and 2^1022 |
| 11 | "AC11 input errors" | every input error, both run errors, both sides of L = 2w + 1 + q, no defaults |
| 12 | "AC12 result independent of threads" | 1, 3, 4, 3000 tasks and the default give equal results |
| 13 | "AC13 element types" | Double64 and BigFloat within 1e-20, also for rank 1; rank 2 for a direction 1e-20 times weaker; Float32 equals the same values in Float64 |
| 17 | "AC17 extreme ranges and the rank limit (D163)" | the two defects of stage 03; rank 1 and 2 on both sides of 100 eps; radii above the largest number |
| none | "views, input unchanged" | a view gives the result of its copy; the series is not modified |
| 14, 15, 16 | none (stage 04) | Python oracle, Figure 2 of Eckmann1986, report |

## Assumed API

Submodule TimeSeries, exported through `Chaoslab`. All errors, the run errors too, are `ArgumentError`.

- `eckmann_ruelle_spectrum(s, k; tau, w, neighbours, ntasks = Threads.nthreads())` returns `(; exponents, count, radius, residual, rank)`.
- `k` is the matrix dimension d of the spec, named as in the other functions of the layer; `neighbours` is q.
- `exponents[j]` and `count[j]`, j = 1 .. k, are lambda_j and c_j. `radius[t]`, `residual[t]` and `rank[t]`, t = 1 .. K, belong to the reference vector 1 + (t-1) tau.

## Cases worked out by hand (criterion 3)

Indices are 1-based. For d = 1 the fitted slope is sum(dx dy) / sum(dx^2) over the neighbours.

Case A: series 1, 2, 0, 0, 3, 1, 2, 4; d = 1, tau = 1, w = 1, q = 2; seven vectors, every radius 1.

| a | Neighbours | Slope | Mean squared residual |
|---|------------|-------|-----------------------|
| 1 | 3, 4, 7 | 1 | 2 |
| 2 | 5, 6 | -1/2 | 9/4 |
| 3 | 1, 6 | 2 | 0 |
| 4 | 1, 6 | -1 | 0 |
| 5 | 2, 7 | -1 | 4 |
| 6 | 2, 3, 4 | -1/3 | 26/9 |
| 7 | 1, 5 | -1/2 | 25/4 |

Vector 6 is at distance 0 from vector 1 and vector 7 from vector 2. Exponent: ln(1/6) / 7.

Case B: series 1, 2, 2, 0, 2, 1, 0, 3; same settings. Slopes -1, 0, -1, -1, -1, 0, -1; radii 1, 2, 1, 1, 2, 1, 2; mean squared residuals 1/2, 5/3, 1, 1, 0, 8/3, 1/2. The two slopes of 0 are left out: count 5, exponent 0.

Case C: series 1, 1, 1, 1, 2, 0, 1, 1, 2, 0; d = 2, tau = 2, w = 0, q = 2; six vectors, references 1, 3, 5, every radius 1, every last row (1, 0), so both exponents are 0.

| a | Neighbours | Mean squared residual |
|---|------------|-----------------------|
| 1 | 3, 4, 5, 6 | 1 |
| 3 | 1, 2, 5, 6 | 1/2 |
| 5 | 1, 2, 3 | 2/3 |

A vector is excluded from the set of reference 5 only by the sample between the two that enter the fit.

Case D: series 4, 2, 4, 4, 2, 4, 4; d = 1, tau = 1, w = 0, q = 2; six vectors. Slopes -1, -1/2, 0, -1, -1/2, 0, so the count is 4 and the exponent ln(1/4) / 4.

## Readings of the spec

- R1. Criterion 6 names a variational method of the library. The library has no Henon map, so the test runs the tangent recursion of the same series, as in `lyap-wolf`.
- R2. Criterion 12 is tested by the number of tasks inside one process. Stage 04 compares processes with 1 and 4 threads.
- R3. U_a and alpha_a are not part of the output. They are tested through radius, rank, residual and exponents.
- R4. The factor 2^1022 of criterion 10 is an addition: squares of the samples leave the range of binary64.
- R5. Amendment D145 replaces the zero limit of A3. The series 3, 2, 3, 4, 3, 3 of "AC11" has only slopes of 0 and must raise the run error.
- R6. "AC17" was written after the code (D163), so it has no RED run. Instead, each of its checks fails on a copy of the code with the matching error; see the verification report. The compensated sum of A4 stays without a test: a plain sum gives results within every limit of the suite.

## RED log

Command: `julia --project=<scratch env> <scratchpad>/lk_red.jl <suite>` (loads Test, includes the suite). Result: 0 pass, 34 Fail, 25 Error. All have the cause `UndefVarError` for `eckmann_ruelle_spectrum`; the failures are error tests of criterion 11, where this is not the expected exception. No parse error and no error inside a helper.

## Check of the tests themselves

- Against a throwaway reference in the scratchpad (not in the repository): all 202 pass, with bounds checks on. The reference is slow, mostly in "AC7".
- Thirty-eight deliberate errors in that reference, run without "AC7". Thirty-six are caught: window, number of neighbours and number of vectors off by one, distance over the wrong samples or in the wrong norm, distances of 0 kept, open ball, ties dropped, wrong image, wrong reference vectors, missing delay or wrong count in the exponent, zero limit and rank limit wrong or missing, solution of low rank without least norm, pivoting ignored, residual wrong, scaling missing or not undone, recursion without its orthogonal factor or in reverse order, exponents sorted, base 2 logarithm, a missing check of an input or run error.
- Two are not caught, because the result is the same: the sign of the diagonal of R does not enter its absolute value, and a series one sample too short raises the run error instead of the input error, both of the same type.
- Four of the thirty-six were not caught by the first version: division by K instead of the count, a rank limit of sqrt(eps) or of binary64 for wider types, and no error when only some references lack neighbours. Case D, the weak-direction tests and one error test were added for them.
