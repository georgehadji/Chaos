# Implementation notes: lyap-rosenstein

Spec: `../../01-spec/output/lyap-rosenstein-spec.md`. Tests: `test/lyap-rosenstein/runtests.jl`, unchanged since stage 02 approval.

## Files

- New: `src/TimeSeries/rosenstein.jl` (56 lines), `bench/lyap-rosenstein.jl`.
- Edited: `src/TimeSeries/TimeSeries.jl` (include, exports), `src/TimeSeries/CONTEXT.md`, `docs/src/api/timeseries.md`.
- No new dependency.

## Design

- The argument checks, the widening to Float64, the scaling by a power of two and the neighbour search are those of `embedding`. The distance and the lower limit for squares are those of `lyap-wolf`.
- The search uses `ntasks` tasks. The curve is computed in one task: it costs n L distances against L^2 for the search.
- The logarithms of each step are added with the compensated sum of Foundation, in the order of the vectors.
- `curve_slope` centres the steps and subtracts the first value of S before the sums, so a large constant in S costs no digits. It knows nothing of the method and can serve row L18.

## Deviations from the spec and additions

- No deviation from E1 to E4 and A1 to A3.
- No error for a distance above the largest number of the element type (test plan, R4): the module returns logarithms, which stay finite.

## Checks

| Check | Result |
|-------|--------|
| New suite, `embedding`, `lyap-wolf` with `--check-bounds=yes`, `-t2` | 208, 194 and 277 pass; new suite 9 s |
| Aqua, JET, layering | 12 and 2 pass |
| Coverage of `rosenstein.jl` | 24 of 24 lines, from the suite without criteria 4 to 7 (they add long series, not branches) |
| Documentation build | passes into a scratch folder, with `remotes = nothing` because that folder is outside the repository; both functions listed |
| All other suites | run in seven parallel parts with `--check-bounds=yes`: 1 439 046 pass, 0 fail, 12 broken (marked so in the existing tests), longest part 19 min |

## Performance (uniform noise, n = 20, best of 5, indicative)

| Call | 1 task | 4 tasks |
|------|--------|---------|
| N = 10^3, k = 1 / k = 5 | 1.3 ms / 5.4 ms | 0.5 ms / 1.6 ms |
| N = 10^4, k = 1 / k = 5 | 108 ms / 375 ms | 30 ms / 96 ms |

## Limits

- The search costs N^2: about 100 times longer for 10 times more samples.
- Limits L1 to L6 of the spec concern the method, not the code.

## Amendment D143 (2026-12-25)

- `curve_slope` converts the values to `promote_type(Float64, float(eltype(S)))` before the subtraction. For a curve in Float64 or wider only the rounding of the sum can change (at most 2.2e-17 in the 64 cases of stage 04).
- The docstrings state the type of the computation and that integers above 2^53 are rounded.
- `lyap-rosenstein` 220 of 220, quality and layering 14 of 14, documentation build passes. The other suites were not run again: nothing in them calls the changed function.
