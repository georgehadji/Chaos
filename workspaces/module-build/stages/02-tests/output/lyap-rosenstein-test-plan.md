# Test plan: lyap-rosenstein

Suite: `test/lyap-rosenstein/runtests.jl`, 208 assertions. Spec: `../../01-spec/output/lyap-rosenstein-spec.md`. Seed: `_config/numerics-defaults.toml`, key `seed`.

## Criterion to test

| Criterion | Test (testset) | Checks |
|-----------|----------------|--------|
| 1 | "AC1 geometric series, exact slope" | ln 2 and -ln 2 within 16 eps for k = 1 to 3, w = 0 and 2; number of pairs |
| 2 | "AC2 case worked out by hand" | neighbours, counts, curve and two slopes of the case below |
| 3 | "AC3 equal to the direct evaluation" | 12 cases against a 256-bit evaluation of E1 to E3; slopes against the normal equations; I1 to I3 |
| 4 | "AC4 logistic recursion" | ln 2 within 0.002 |
| 5 | "AC5 Henon recursion" | within 2% of the tangent exponent |
| 6 | "AC6 regular orbits of the standard map" | 9 cases, absolute value at most 1e-5 |
| 7 | "AC7 noise rises at first, then stays flat" | slope at least 0.9 over 0 to 3, at most 0.01 over 4 to 14 |
| 8 | "AC8 scaling by a power of two" | I4 with 2^-600, 2^-20, 2^20, 2^600 |
| 9 | "AC9 input errors" | every input error of the curve and of the fit, the run error, both sides of L = 2w + 2, no defaults |
| 10 | "AC10 result independent of threads" | 1, 4, 3000 tasks and the default give equal results |
| 11 | "AC11 element types" | Float64, Double64, BigFloat; Float32 equals the same values in Float64 |
| D142 limit (Algorithm section) | "separations too small to square count as 0" | exact counts on 2^0 .. 2^539; none left out in BigFloat |
| 12, 13, 14 | none (stage 04) | Python oracle, program of the authors, report |

## Assumed API

Submodule TimeSeries, exported through `Chaoslab`. All errors, the run error too, are `ArgumentError`.

- `rosenstein_curve(s, k; tau, w, n, ntasks = Threads.nthreads())` returns `(; divergence, count, index)`. `divergence[i+1]` is S(i) and `count[i+1]` is c(i), i = 0 .. n; `index[a]` is the neighbour of vector a, 1-based.
- `curve_slope(S, steps)` returns the least-squares slope of S(i) over the unit range `steps`, for example `1:8`. Steps count from 0 as in the spec. The name is general because row L18 will need the same fit.

## Case worked out by hand (criterion 2)

Series 2, 0, 2, 0, 5, 0, 3, 3; k = 2, tau = 1, w = 1, n = 2. Seven vectors: (2,0), (0,2), (2,0), (0,5), (5,0), (0,3), (3,3); the first L = 5 are used. Indices are 1-based, table entries are squared distances.

| a | Candidates (squared distance) | Neighbour | i = 0 | i = 1 | i = 2 |
|---|-------------------------------|-----------|-------|-------|-------|
| 1 | 3 (0), 4 (29), 5 (9) | 3 | 0 | 9 | 9 |
| 2 | 4 (9), 5 (29) | 4 | 9 | 9 | 4 |
| 3 | 1 (0), 5 (9) | 1 | 0 | 9 | 9 |
| 4 | 1 (29), 2 (9) | 2 | 9 | 9 | 4 |
| 5 | 1 (9), 2 (29), 3 (9) | 1, by the tie rule | 9 | 1 | 10 |

Counts 3, 5, 5. S(0) = ln 3, S(1) = (4/5) ln 3, S(2) = ln(9^2 4^2 10) / 10.

## Readings of the spec

- R1. Criterion 5 names a variational method of the library. The library has no Henon map, so the test runs the tangent recursion of the same series, as in `lyap-wolf`.
- R2. The numbers of the source's Tables I to III are not used as regression values, because they have no row in `benchmarks.md`. They are for the report of criterion 14.
- R3. Criterion 10 is tested by the number of tasks inside one process. Stage 04 compares processes with 1 and 4 threads.
- R4. The error of D141 for a distance above the largest number does not apply: no distance is returned, and the logarithms are finite.

## RED log

Command: `julia --project=<scratch env> -t 4 <scratchpad>/lr_red.jl <suite>` (loads Test, includes the suite). Result: 0 pass, 29 Fail, 26 Error. All 55 have the cause `UndefVarError` for `rosenstein_curve` or `curve_slope`; the 29 failures are error tests of criterion 9, where this is not the expected exception. No parse error and no error inside a helper.

## Check of the tests themselves

- Against a throwaway reference in the scratchpad (not in the repository): 208 of 208 pass, 8 s.
- Nineteen deliberate errors in that reference are all caught: window off by one (both ways), one vector too few, mean over all pairs instead of the counted ones, zeros kept, no result for an empty step instead of the error, no lower limit for the squares, base 2 logarithm, scale not added back, root mean square and median instead of the mean logarithm, partner not moved forward, one coordinate only, delay ignored in the separation and in the search, slope from the end points, steps shifted by one, range limit off by one, fit on one point.
- The first version of the test for "no pair left at a later step only" used a wrong series and failed against the reference; it was corrected.

## Amendment D143 (2026-12-25)

| Criterion | Test (testset) |
|-----------|----------------|
| D143a | "D143a slope of narrow element types" |
| D143b | "D143b views, offset indices, input unchanged" |

- 12 new assertions, 220 in all. No existing test changed.
- RED: against the stage 03 code six assertions of D143a fail (for example -1 instead of 255, NaN instead of 1). D143b passes on that code: it closes gaps in the tests, not an error.
