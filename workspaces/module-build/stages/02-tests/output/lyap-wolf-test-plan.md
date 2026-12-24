# Test plan: lyap-wolf

Suite: `test/lyap-wolf/runtests.jl`, 254 assertions. Spec: `../../01-spec/output/lyap-wolf-spec.md`. Seed: `_config/numerics-defaults.toml`, key `seed`.

## Criterion to test

| Criterion | Test (testset) | Checks |
|-----------|----------------|--------|
| 1 | "AC1 geometric series, exact exponent" | ln 2 and -ln 2 within 4 eps for k = 1 to 3, E = 1 and 3, with every candidate accepted and with none; the second run ends early with every pair kept |
| 2 | "AC2 case worked out by hand" | every step record of the case below |
| 3 | "AC3 every step equals the direct evaluation" | 18 cases against a 256-bit evaluation of A1 to A6; I1 to I3 |
| 4 | "AC4 logistic recursion" | ln 2 within 0.005 |
| 5 | "AC5 Henon recursion" | within 5% of the tangent exponent |
| 6 | "AC6 regular orbits of the standard map" | 18 cases, absolute value at most 0.001 |
| 7 | "AC7 noise gives a positive value" | at least 1 |
| 8 | "AC8 scaling by a power of two" | I4 with 2^-20, 2^20 and also 2^-600, 2^600 |
| 9 | "AC9 input errors" | every input error, the run error, no default except theta |
| 10 | "AC10 result independent of threads" | see R2 |
| 11 | "AC11 element types" | Float64, Double64, BigFloat; Float32 equals the same values in Float64 |
| 12, 13, 14 | none (stage 04) | Python oracle, program of the source, report |

## Assumed API

Submodule TimeSeries, exported through `Chaoslab`. Indices are 1-based. All errors, the run error too, are `ArgumentError`.

`wolf_exponent(s, k; tau, evolve, w, dmin, dmax, theta = 0.3)` returns a named tuple:

| Field | Content |
|-------|---------|
| `exponent` | lambda_1 per sample, natural logarithm (E3) |
| `early` | true when a kept pair reached the end of the data (A5) |
| `i`, `j` | pair of each step |
| `distance`, `growth` | d and g of each step (E2) |
| `kind` | `:first`, `:direct` (within d_max and theta), `:relaxed`, `:kept` |

`dmax = Inf` is allowed and accepts every distance.

## Case worked out by hand (criterion 2)

Series 6, 0, 1, 2, 1, 0, 12, 0; k = 2, tau = 1, E = 1, w = 1, d_max = 1.5, theta_0 = 0.3. Six usable vectors: (6,0), (0,1), (1,2), (2,1), (1,0), (0,12). Indices are 1-based. The limits z d_max are 1.5, 3, 4.5, 6, 7.5, in squares 2.25, 9, 20.25, 36, 56.25.

| Step | Pair | d^2 | Evolved separation | d'^2 | Candidates for the next pair: m (distance squared, angle) | Choice |
|------|------|-----|--------------------|------|-------------------------------------------------------------|--------|
| 1 | 1, 4 (first) | 17 | (-1, 1) | 2 | 4 (4, 0.785), 5 (2, 0), 6 (121, 0.785) | 5, within d_max |
| 2 | 2, 5 | 2 | (1, -10) | 101 | 1 (29, 1.091), 5 (4, 0.100), 6 (101, 0) | 5, at z = 2 |
| 3 | 3, 5 | 4 | (2, -11) | 125 | 1 (17, 1.146), 2 (4, 1.391), 6 (125, 0) | 1, angle limit 1.2 at z = 3 |
| 4 | 4, 1 | 17 | (1, -1) | 2 | 1 (25, 0.785), 2 (2, 0), 3 (4, 0.785) | 2, within d_max |
| 5 | 5, 2 | 2 | (-1, 10) | 101 | 1 (180), 2 (121), 3 (101), 4 (125): all beyond 7.5 | none, pair kept as 6, 3 |
| 6 | 6, 3 (kept) | 101 | (12, 0) - (2, 1) = (10, -1) | 101 | the fiducial point leaves the usable range | end, not early |

## Readings of the spec

- R1. Criterion 5 names a variational method of the library. The library has no Henon map, so the test runs the tangent recursion of the same series. The value of Wolf1985, Table I, is not used, because it has no row in `benchmarks.md`.
- R2. Criterion 10: the method is a sequence of steps, so the planned code is sequential and has no task argument. The test compares four calls that run at the same time with one call. Stage 04 compares processes with 1 and 4 threads.
- R3. Criterion 3 uses (tau, w, d_min) = (1, 0, 0), (1, 9, 0) and (2, 9, 0.02 R). The spec asks only for the first two; the third covers the delay and the lower limit.
- R4. Criterion 1 checks "accepts every candidate" with `dmax = Inf`.

## RED log

Command: `julia --project=. -t2 <scratchpad>/lw_red.jl` (loads Test and Chaoslab, includes the suite). Result: 0 pass, 38 Fail, 31 Error. Every one of the 69 has the cause `UndefVarError: wolf_exponent not defined`; the 38 failures are error tests of criterion 9, where this is not the expected exception. No parse error and no error inside a helper.

## Check of the tests themselves

- Against a throwaway reference in the scratchpad (not in the repository): 254 of 254 pass, 22 s.
- Thirteen deliberate errors in that reference are all caught: last index among equal angles, window off by one (in the search and for the first partner), relaxing to 4 d_max only, signed orientation, d_min ignored (in the search and for the first partner), one delay too few vectors, early end not reported, angle limit not doubled, base 2 logarithm, no division by E, delay ignored in the angle. The first version of the suite missed the error "d_min ignored in the search" and did not test a delay above 1 step by step; the third case of R3 was added for this.
