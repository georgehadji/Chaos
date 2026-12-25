# Test plan: lyap-kantz

Suite: `test/lyap-kantz/runtests.jl`, 324 assertions. Spec: `../../01-spec/output/lyap-kantz-spec.md`. Seed: `_config/numerics-defaults.toml`, key `seed`.

## Criterion to test

| Criterion | Test (testset) | Checks |
|-----------|----------------|--------|
| 1 | "AC1 geometric series, exact slope" | ln 2 and -ln 2 within 32 eps for k = 1 to 3, w = 0 and 2, two ball sizes each; counts |
| 2 | "AC2 case worked out by hand" | numbers of neighbours, counts and curve of the case below, for c_min = 2 and 1 |
| 3 | "AC3 equal to the direct evaluation" | 24 cases against a 256-bit evaluation of E1 to E3; I1 to I3 |
| 4 | "AC4 logistic recursion" | ln 2 within 0.01 |
| 5 | "AC5 Henon recursion" | within 4% of the tangent exponent |
| 6 | "AC6 regular orbits of the standard map" | 18 cases, absolute value at most 1e-4 |
| 7 | "AC7 noise rises in the first step only" | first step at least 2.5, slope over 1 to 14 at most 0.01 |
| 8 | "AC8 scaling by a power of two" | I4 with 2^-600, 2^-20, 2^20, 2^600, and 2^1023 |
| 9 | "AC9 input errors" | every input error, both run errors, both sides of L = 2w + 2, no defaults |
| 10 | "AC10 result independent of threads" | 1, 3, 4, 3000 tasks and the default give equal results |
| 11 | "AC11 element types" | Float64, Double64, BigFloat; the curve itself in 256 bits; Float32 equals the same values in Float64 |
| none | "views, input unchanged" | a view gives the result of its copy; the series is not modified |
| 12, 13, 14 | none (stage 04) | Python oracle, program of the source (K8), report |

## Assumed API

Submodule TimeSeries, exported through `Chaoslab`. All errors, the run errors too, are `ArgumentError`.

- `kantz_curve(s, k; tau, w, n, radius, min_neighbours, ntasks = Threads.nthreads())` returns `(; divergence, count, neighbours)`. `divergence[i+1]` is S(i) and `count[i+1]` is c(i), i = 0 .. n; `neighbours[a]` is |U_a|, a = 1 .. L, also for the vectors with fewer than `min_neighbours`.
- `radius` is eps of the spec and `min_neighbours` is c_min. The name `eps` is avoided because it is a function of Julia.
- The slope is `curve_slope` of `lyap-rosenstein`, unchanged.

## Case worked out by hand (criterion 2)

Series 0, 1, 2, 3, 1, 1, 2, 2, 5; k = 2, tau = 1, w = 1, n = 2, eps = 1. Eight vectors, the first L = 6 are used: (0,1), (1,2), (2,3), (3,1), (1,1), (1,2). Indices are 1-based. The followed sample of vector a is s_{a+1+i}.

| a | Neighbours | i = 0 | i = 1 | i = 2 |
|---|------------|-------|-------|-------|
| 1 | 5, 6 | 1/2 | 0 | 3/2 |
| 2 | 5, 6 | 1/2 | 1 | 5/2 |
| 3 | 6 | 1 | 1 | 4 |
| 4 | none | | | |
| 5 | 1, 2 | 1/2 | 1/2 | 1 |
| 6 | 1, 2, 3 | 2/3 | 2/3 | 10/3 |

- c_min = 2: vector 3 is left out. Counts 4, 3, 4; S = ln(1/12)/4, ln(1/3)/3, ln(25/2)/4.
- c_min = 1: counts 5, 4, 5; S = ln(1/12)/5, ln(1/3)/4, ln(50)/5.
- Distances equal to eps occur, for example between vectors 1 and 5.

## Readings of the spec

- R1. Criterion 5 names a variational method of the library. The library has no Henon map, so the test runs the tangent recursion of the same series, as in `lyap-wolf`.
- R2. Criterion 10 is tested by the number of tasks inside one process. Stage 04 compares processes with 1 and 4 threads.
- R3. A ball size that is finite and positive as given, but not in the working precision (1e400 or 1e-400 with a binary64 series), is an input error.
- R4. The factor 2^1023 of criterion 8 is an addition. The Henon series then fits in binary64 but differences of its samples do not.
- R5. A `min_neighbours` larger than any number of neighbours gives the run error "no reference", also for values above the range of Int.

## RED log

Command: `julia --project=<scratch env> <scratchpad>/lk_red.jl <suite>` (loads Test, includes the suite). Result: 0 pass, 42 Fail, 34 Error. All 76 have the cause `UndefVarError` for `kantz_curve`; the 42 failures are error tests of criterion 9, where this is not the expected exception. No parse error and no error inside a helper.

## Check of the tests themselves

- Against a throwaway reference in the scratchpad (not in the repository): 324 of 324 pass, about 7 s; the same with bounds checks on.
- Twenty-nine deliberate errors in that reference are all caught: window off by one (both ways), one vector too few, open instead of closed ball, Euclidean norm, first coordinate only, delay ignored in the ball and in the followed sample, first instead of last sample followed, partner not moved forward, curve one step late, signed differences, mean of logarithms instead of logarithm of the mean, largest instead of mean separation, sum instead of mean, division by all references, zeros kept, c_min exclusive or ignored, numbers of neighbours reported only for used vectors, base 2 logarithm, scale not added back or added with a binary64 ln 2, ball size not scaled, no scaling at all, no check of an empty step, of a missing reference, or of the converted ball size.
- One of them, the binary64 ln 2, was not caught by the first version. The 256-bit curve test of criterion 11 was added for it.
