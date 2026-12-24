# Implementation notes: lyap-wolf

Spec: `../../01-spec/output/lyap-wolf-spec.md`. Tests: `test/lyap-wolf/runtests.jl`, unchanged since stage 02 approval.

## Files

- New: `src/TimeSeries/wolf.jl` (95 lines), `bench/lyap-wolf.jl`.
- Edited: `src/TimeSeries/TimeSeries.jl` (include, export, `using ..Foundation`), `src/TimeSeries/CONTEXT.md`, `docs/src/api/timeseries.md`, `docs/src/index.md`.
- No new dependency.

## Design

- The argument checks, the widening to Float64 and the scaling by a power of two are those of `embedding`.
- One pass over the vectors serves a whole replacement step. It keeps the best candidate (smallest angle, then smallest distance, then smallest index) of each distance shell between (z - 1) d_max and z d_max, z = 1 to 5. Running these five entries together gives the best within each z d_max, and the limits of A4 are then relaxed on five numbers. A plain reading of A4 repeats the pass up to 20 times.
- Sequential, no task argument (test plan, R2).
- The growths are added with the compensated sum of Foundation.

## Deviations from the spec and additions

- No deviation from A1 to A6.
- `d_max` infinite is allowed. A distance above the largest number of the element type is an `ArgumentError`, as in `embedding` (D141).
- The angle limits below pi are doubled from theta as in the spec. Since angles are at most pi/2, the last limit accepts every candidate within 5 d_max, so a pair is kept only when there is none.

## Checks

| Check | Result |
|-------|--------|
| New suite with `--check-bounds=yes`, `-t2` | 254 pass, 30 s |
| Same partners as the throwaway reference of stage 02 (plain reading of A4) | N = 10^3 and 10^4, k = 1 and 5: equal at every step |
| Coverage of `wolf.jl` | 64 of 64 lines, from the suite without criteria 4 to 7 (they add long series, not branches) |
| Documentation build | passes into a scratch folder, with `remotes = nothing` because that folder is outside the repository; `wolf_exponent` listed |
| Existing suites, quality, layering | run in seven parallel parts with `--check-bounds=yes`: 1 439 506 pass, 1 fail, 12 broken (marked so in the existing tests), longest part 19 min. The failure was JET on this module: `zeros(T, 5)` for the buffers has no certain type when the series type is unknown. After the change to `fill(zero(T), 5)`, quality, layering, `embedding` and `lyap-wolf` were repeated and pass (462 of 462). The other suites were not repeated: only this line changed and no other module uses it |

## Performance (uniform noise, one thread, indicative)

| Call | Time |
|------|------|
| N = 10^3, k = 1 / k = 5 | 11 ms / 6 ms |
| N = 10^4, k = 1 / k = 5 | 1.3 s / 0.5 s |

At k = 1 half of the noise samples lie within 5 d_max and each of them is compared; in real series fewer do. For k = 1 the plain reference is faster (0.26 s), for k = 5 slower (2.7 s).

## Limits

- Cost grows with N^2 / E.
- The records take about 380 bytes per step in total.
- Limits L1 to L5 of the spec concern the method, not the code.

## Rework after the stage 04 review (D142, 2026-12-24)

- `_replacement!` orders candidates by the squared cosine; the evolved separation is scaled by a power of two so that the square stays in range.
- `_tiny` is the smallest separation whose square keeps all digits; smaller ones count as 0.
- theta is compared with pi/2 in its own type and must not become 0 in the type of the computation.
- Suite 277 pass with bounds checks on; `embedding`, Aqua, JET and layering pass; coverage of `wolf.jl` 68 of 68 lines. The other suites were not repeated: no other file of the library changed.
