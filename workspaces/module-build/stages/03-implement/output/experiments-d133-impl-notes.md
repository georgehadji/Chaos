# Experiments Amendment D133: implementation notes (2026-12-22)

Spec: `../../01-spec/output/experiments-spec.md`, "Amendment D133". Tests: `test/experiments/ex_d133.jl`.

## Changes

| File | Change |
|------|--------|
| `src/Diagnostics/residuals.jl` | `det_threshold` returns `symp_threshold` for a matrix larger than 2 x 2 (item 1) |
| `src/Lyapunov/orthonormalize.jl` | `orthogonality_threshold` takes an optional last argument `gw_power` (1 or 2) |
| `src/Lyapunov/qr_spectrum.jl`, `svd_spectrum.jl` | `QRSpectrum` keyword and field `gw_power`, default 1; any other value than 1 or 2 is refused |
| `src/Experiments/run_record.jl` | `_gw_power(alg, k)`: 2 for CGS with k >= 3, else 1; `_estimator` takes the number of columns (default 2) |
| `src/Experiments/run_systems_record.jl` | the per-handoff check and the recorded `orth` threshold use the item's columns k |
| `src/Experiments/run_systems_estimators.jl` | the pilot spectrum of a `clv` item uses the same rule |
| `src/Experiments/run_pilot.jl`, `run_cli.jl` | `diagnostics_cells`, `diagnostics_warnings`; `chaoslab pilot` prints one line per warning |

## Points the spec does not state

- The recorded `orth` threshold of an item with fewer columns than d used k = d; it now uses the item's k, the value of the per-handoff check. Only the stored attribute of such items changes.
- A row of `diagnostics_cells` counts each start once over the integrators, frames, modes and tau it ran with; the start is exceeded if any of these runs is (stage 04 finding M1, fixed there).
- The printed warning lines of `chaoslab pilot` are an addition to item 3.
- The provenance record of `QRSpectrum` names `gw_power` only when it is not 1, so every earlier record is unchanged (stage 04 finding L3). The runner also stores the threshold in force per orbit.
- `det_threshold` decides by the matrix size, so a scalar M gives the 2 x 2 rule.

## Limits

- The `det` check above d = 2 sees errors of order 1e-11 at N = 10, not 1e-13 (spec, "What is lost").
- The item hash holds the code version, so chunks computed before D133 are stale for the new code and are computed again.

## Test results (2026-12-22)

- Full suite (`Pkg.test`, `-t 8`): 1438298 pass, 3 fail, 0 error, 3 broken. The 3 failures were one error of the fixture `ex_d133.jl` (D133c): the campaign ran with lifted coordinates and the reference orbit with wrapped ones. Fixed with the owner's approval ("Εγκρίνω τη διόρθωση"): `coordinate_mode = ["wrapped"]`, as in the study. No source file changed after this run.
- Experiments suite after the fix, in three parts that together run all 58 files: 4861 + 4427 + 3658 = 12946 pass, 0 fail, 0 error.
- Line coverage: `src/Experiments` 98.2% (4982 of 5072), `src/Diagnostics` 100% (45 of 45).

## Performance (`verify` environment, one thread, BenchmarkTools medians, two runs before and two after)

| Entry | Before (us) | After (us) |
|-------|-------------|------------|
| 1000 steps CGS 4 x 4 (`gw_power = 2` after) | 339, 378 | 384, 385 |
| 1000 steps CGS 2 x 2 | 130, 131 | 131, 117 |
| 1000 steps RGS 2 x 2 | 135, 135 | 136, 135 |

No allocations. The spread between two runs of the same code reaches 11%, so no slowdown is resolved.
