# Implementation notes: embedding

Code (new): `src/TimeSeries/TimeSeries.jl` (12 lines), `src/TimeSeries/embedding.jl` (99), `src/TimeSeries/CONTEXT.md`, `bench/embedding.jl`, `docs/src/api/timeseries.md`. Edited: `src/Chaoslab.jl` (include, using, re-export), `docs/make.jl`, `docs/src/api.md`, `docs/src/index.md`. First module of the layer TimeSeries. No new dependency. Tests untouched since stage 02.

## Status

| Run | Result |
|-----|--------|
| New suite, `-t2` | 130 pass, 0 fail, first run after the code was written; 7.5 s of evaluation |
| New suite with `--check-bounds=yes`, `-t2` | 130 pass, 10 s |
| Coverage of `src/TimeSeries` | 54 of 54 lines |
| Documentation build | passes into a scratch folder, the three functions listed; the build into `docs/build` failed on this machine (`rm("build")`: permission denied on an old generated folder) |
| Existing suites, quality, layering | 1 439 058 pass, 0 fail, 0 error, 12 broken (marked so in the existing tests), Aqua, JET and layering included; run in seven parallel parts with `--check-bounds=yes`, longest part 18 min |

## Design

- `nearest_neighbours` is a direct search. For each vector it reads the candidates before and after the excluded window in increasing order and keeps a strictly smaller distance, which gives the smallest index among ties. Work is cut into `ntasks` contiguous parts; each task writes its own entries, so the result does not depend on `ntasks`.
- `false_neighbours` calls it once per dimension with L = N - k tau. R_A is the standard deviation with divisor N.
- The series is copied once into a dense vector of its floating-point type, so ranges and views work and Double64 and BigFloat stay what they are.

## Additions to the spec

- An overflow of the squared distances (samples near 1e154 and above in Float64) raises `ArgumentError`. Without it a vector would get index 0. The spec does not name this error and no test covers it; it was checked by hand with samples of 1e200.
- `ntasks < 1` raises `ArgumentError`.

## Performance (one run on the main machine, indicative)

| Call | Time |
|------|------|
| `nearest_neighbours`, N = 10^3, k = 1 / k = 6, 1 task | 1.0 ms / 9.3 ms |
| `nearest_neighbours`, N = 10^4, k = 1 / k = 6, 1 task | 105 ms / 697 ms |
| `false_neighbours`, N = 10^4, k_max = 6, 1 task / 4 tasks | 1.9 s / 0.50 s |

## Limits

- Cost grows with N^2: about 100 times the figures above at N = 10^5.
- Differences below about 1e-162 in Float64 square to 0, so the distance is reported as 0.
- With code coverage on, the suite takes 2 min 8 s on 1 thread and 4 min 37 s on 2 threads instead of 7.5 s, because the counters sit in the inner loop. CI runs with 2 threads and the default coverage of its test action, so each of the four Julia jobs is expected to grow by a few minutes (not measured on CI).

## Rework after the stage 04 review (D141, 2026-12-24)

- `_checked` tests the arguments before converting them to Int, requires 1-based indexing and widens the series to at least Float64. `_window` tests w against L without forming `2w + 2`.
- `_exponent` gives the power of two by which the search divides the series; `nearest_neighbours` scales the distances back. This replaces the overflow error listed under "Additions to the spec".
- The threaded loop is a function of its own, `_search!`, so no captured variable is reassigned.
- Suite 194 pass; Aqua, JET and layering pass; coverage of `src/TimeSeries` 68 of 68 lines. No other source file changed since the full run above, and no other module uses TimeSeries, so the other suites were not repeated.
- Speed unchanged: old and new code side by side give 199 to 253 ms and 195 to 216 ms at N = 10^4, k = 1, and 882 to 1006 ms and 907 to 992 ms at k = 6. The machine was slower than when the table above was made.
- With coverage on, the suite took 9 min 19 s on 2 threads while three other jobs ran.
