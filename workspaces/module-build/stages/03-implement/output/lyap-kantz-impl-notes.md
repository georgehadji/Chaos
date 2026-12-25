# Implementation notes: lyap-kantz

Spec: `../../01-spec/output/lyap-kantz-spec.md`. Tests: `test/lyap-kantz/runtests.jl`, unchanged since stage 02 approval.

## Files

- New: `src/TimeSeries/kantz.jl` (82 lines), `bench/lyap-kantz.jl`.
- Edited: `src/TimeSeries/TimeSeries.jl` (include, export), `src/TimeSeries/CONTEXT.md`, `docs/src/api/timeseries.md`.
- No new dependency.

## Design

- The argument checks, the widening to Float64 and the scaling by a power of two are those of `embedding`; the slope is `curve_slope` of `lyap-rosenstein`, unchanged.
- The neighbour search is new, because `embedding` gives only the nearest neighbour, in the Euclidean norm.
- Each task takes a contiguous part of the reference vectors, finds the ball and adds the separations in the same pass. No list of pairs is stored. Each vector has its own column, and its sums run over b in increasing order, so the result does not depend on the number of tasks.
- The logarithms of each step are added with the compensated sum of Foundation. The separations inside a ball are added directly: they are positive, so the relative error is at most about the number of neighbours times 1.1e-16.

## Deviations from the spec and additions

- No deviation from E1 to E4 and A1 to A3.
- Addition: a ball size that is finite and positive as given but not in the working type is an input error (test plan, R3).

## Checks

| Check | Result |
|-------|--------|
| New suite with `--check-bounds=yes`, `-t 2` | 324 of 324, 8 s |
| Aqua, JET, layering | 12 and 2 pass |
| `embedding`, `lyap-wolf`, `lyap-rosenstein` | 194, 277 and 220 pass |
| Coverage of `kantz.jl` | 46 of 46 lines, from the suite without criteria 4 to 7 (they add long series, not branches) |
| Documentation build | passes into a scratch folder; the function is listed |
| All other suites | seven parallel parts with `--check-bounds=yes`: 1 439 047 pass, 0 fail, 12 broken (marked so in the existing tests), longest part 17 min |
| Review by a second agent | 532 random cases against a 3000-bit brute force without a difference; one LOW finding, below |

One sentence of the docstring was added after the runs of the other suites. The new suite, Aqua, JET, layering, coverage and the documentation build were run after it.

## Performance (uniform noise on [0, 1), n = 20, ball size 0.1, best of 5, indicative)

| Call | Mean number of neighbours | 1 task | 4 tasks |
|------|---------------------------|--------|---------|
| N = 10^3, k = 1 / k = 5 | 179 / 0.24 | 2.2 ms / 2.2 ms | 0.8 ms / 0.7 ms |
| N = 10^4, k = 1 / k = 5 | 1894 / 2.5 | 347 ms / 256 ms | 83 ms / 81 ms |

## Limits

- The search costs N^2, and a large ball adds n times the number of pairs.
- Review finding (LOW): the series is divided by the power of two of its largest sample, so separations more than about 1e285 times smaller lose digits or vanish, which gives a wrong curve or a false "every mean separation is 0". The docstring states the limit. The spec excludes underflow (I4), and no code was added for it.
- Limits L1 to L7 of the spec concern the method, not the code.
