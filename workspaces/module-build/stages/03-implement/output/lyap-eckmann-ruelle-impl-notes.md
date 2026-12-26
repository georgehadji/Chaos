# Implementation notes: lyap-eckmann-ruelle

Spec: `../../01-spec/output/lyap-eckmann-ruelle-spec.md`, with amendment D145. Tests: `test/lyap-eckmann-ruelle/runtests.jl`, unchanged since stage 02.

## Files

- New: `src/TimeSeries/eckmann_ruelle.jl` (129 lines), `bench/lyap-eckmann-ruelle.jl`.
- Edited: `src/TimeSeries/TimeSeries.jl` (include, export, `LinearAlgebra`), `src/TimeSeries/CONTEXT.md`, `docs/src/api/timeseries.md`.
- No new dependency: `LinearAlgebra` is already one of the package.

## Design

- The checks of the series, the widening to Float64 and the scaling by a power of two are those of `embedding`. The window has its own check, because here L >= 2w + 1 + q.
- Search: the q smallest distances so far are kept in order, and the loop over the samples of a pair stops once it passes the largest of them. The ball is then read from the stored distances, so ties at the q-th distance are included.
- Fit: QR with column pivoting. Below full rank a second QR of the truncated triangular factor gives the solution of least norm.
- Fits run in parallel over contiguous parts of the reference vectors, each task writing its own entries. The recursion is sequential, with the compensated sum of Foundation.

## Deviations from the spec and additions

- No deviation from E1 to E8 and A1 to A4 (D145).
- Addition: a radius or residual that is not finite after scaling back is an error, as in `nearest_neighbours`.

## Checks

| Check | Result |
|-------|--------|
| New suite with `--check-bounds=yes`, `-t 4` | 202 of 202, 17 s |
| Aqua, JET, layering | 12 and 2 pass |
| `embedding`, `lyap-wolf`, `lyap-rosenstein`, `lyap-kantz` | 194, 277, 220 and 324 pass |
| Coverage of `eckmann_ruelle.jl` | 80 of 80 lines, from the suite without criteria 5 to 7 (they add long series, not branches) |
| Documentation build | passes into a scratch folder; the function is listed |
| All other suites | seven parallel parts: 1 439 724 pass, 2 fail, 12 broken (marked so in the existing tests), longest part 19 min; both failures explained below |
| Against the throwaway reference of stage 02 | 6000 random cases, one difference in `count`, explained under Limits |
| Review by a second agent | 1600 random cases against a brute force written from the spec; findings below |

The two failures are the byte comparisons in `test/analysis/an_pipeline.jl:257` and `test/experiments/ex_manifest.jl:191`. The compared files contain the commit of the repository, and another session committed while the suites ran. Both pass when rerun on an unchanged tree.

The four neighbouring suites and the other suites ran before the two fixes of the review. Those fixes touch only `eckmann_ruelle.jl`, which these suites do not use. The new suite, Aqua, JET, layering, coverage, the 6000 random cases and the documentation build were run after them. The brute force of the review was not rerun.

## Review findings

- HIGH, fixed: the Frobenius norm of D145 was computed as the root of a sum of squares, which overflows for slopes above about 1e154. Every diagonal entry of that map was then left out. Example: series 0, 1e-160, 3e-160, 7e-160, 1 with d = 1, q = 1, w = 0 gave ln 2 instead of 92.28. Now computed with `norm` and `hypot`.
- MEDIUM, fixed: the residual underflowed to 0 below about 1e-160 of the largest sample. Now computed with `norm`.
- LOW, documented: after a diagonal entry of 0 the QR factorisation is not unique, so the other exponents can depend on rounding as well. This follows from E6 and E7. The docstring says so.
- LOW, not changed: for differences more than about 1e285 times smaller than the largest sample the error message speaks of singular maps. The docstring excludes that range.
- The suite has no test for the two fixed findings, because tests are not edited at this stage. Proposed for stage 02: the series above with count 4 and exponent (3 ln 2 + ln 2.5e159) / 4, and a residual near 1e-200 compared with the same call in arbitrary precision.

## Performance (uniform noise, tau = 1, w = 9, q = d + 4, best of 5, indicative)

| Call | 1 task | 4 tasks |
|------|--------|---------|
| N = 10^3, d = 1 / d = 5 | 6 ms / 16 ms | 5 ms / 7 ms |
| N = 10^4, d = 1 / d = 5 | 0.19 s / 0.71 s | 0.09 s / 0.22 s |

## Limits

- The search costs K N, and a large q adds up to q steps per pair: N = 3000, d = 3, q = 2900 takes 4 s on a loaded machine.
- For series with very few distinct values (0, 1, 2) and q = d, a diagonal entry can come out near the zero limit of D145, found at 0.4 and at 1.8 times the limit. Rounding then decides whether it is counted, and a counted one adds about -35 to its sum. Repeated runs give the same bits; another implementation may not. Criterion 14 already compares such cases separately.
- Limits L1 to L7 of the spec concern the method, not the code.
