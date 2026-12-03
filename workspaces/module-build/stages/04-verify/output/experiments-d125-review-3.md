# Review 3, module Experiments, Amendments D125, D126, D127 (code at 5e7144f)

Scope: spec amendments (lines 1127 to 1500), `git diff 6211662 5e7144f -- src/ _config/numerics-defaults.toml`, current `src/Experiments/`, library functions called, `schema/run-store.md` D125 section. Independent: no stage 03 notes, test plan, tests or earlier stage 04 output read. Read-only except this file. No full campaign run; spot checks with scratch Julia scripts.

Counts: CRITICAL 0, HIGH 0, MEDIUM 4, LOW 12.

## Findings

| Id | Sev | Where | Finding | Spec | Failure scenario |
|----|-----|-------|---------|------|------------------|
| F1 | MEDIUM | `systems_panel.jl:40` (`failed = falses(M)`), written at `:24` from `_par` tasks | A `BitVector` is written from several tasks. Bits share 64-bit words, so concurrent writes lose updates. Confirmed with a scratch test: 200000 writes under 4 threads left 193126 to 199602 bits set (expected 200000). | I42 (results independent of thread count) | A panel with failed screening points: the failed set, and so the `failed` versus `no_ratio` counts and any later redraw, depends on thread count and timing. Classification of successful points is unaffected. Fix: `zeros(Bool, M)` or `Vector{Bool}`. |
| F2 | MEDIUM | `systems_panel.jl:22` | Blanket `catch e` in `_screen_points!` turns any exception (including programming errors, `MethodError`, `InexactError`) into a "failed" point with no message. | R39 (only numerical failures are counted) | A bug in a new kind is reported as a panel with many failed points, not as an error. Rethrow unless `e isa NumericalHealthError` or the documented failure types. |
| F3 | MEDIUM | `run_backend.jl:7`, no other occurrence in `src/` | The R41 note "no device recorder path for the system kind" is never recorded; the sixth fallback reason is applied but carries no text. | R41, run-store backend note | A GPU request on a new kind falls back to CPU with no reason in the store or manifest. |
| F4 | MEDIUM | `run_systems_record.jl:238-251` | Manifest R43 content is incomplete: `integrators` lack canonical text and nominal order; `estimators` lack hash, canonical text, bytes(orbit), fallback reason; `systems` lack `s`; no clv failure-kind counts per chunk. | R43 item 1 | A reader of the manifest cannot rebuild the item hash text or audit clv failures from it. |
| F5 | LOW | `run_systems_estimators.jl:66` | On a cqr failure the whole table (state, series, energy) is set to NaN. | schema D125: blank from the failure row on | Rows before the failure are lost. |
| F6 | LOW | `run_systems_estimators.jl:157` | clv `state` is stored at `t = [0]` but holds the state at the window start. | schema D125 clv state | Label mismatch for a reader that joins on `t`. |
| F7 | LOW | `run_systems_indicator.jl:113` | `check_ofli_frame` runs per item at run time, not once before the first chunk. | R37 item 1 (refuse at campaign start) | A bad OFLI frame is found after earlier chunks are written. |
| F8 | LOW | `run_systems_record.jl:95`, `:113` | Exponents divided by `Float64(h)`: for `T` other than Float64 this is a double rounding with a rounded `h`; the spec says once in the element type with exact `h`. Same for the Float64 `h` given to `ClvGinelli` in `run_systems_estimators.jl`. | E55, R40 | Last-bit differences between precisions for flow items only (`h = 1/20` is not exact in binary). |
| F9 | LOW | `run_plan.jl:216` | Chunk key appends ` frame=.. vectors=..` and an optional ` integrator=..`; the spec text is `frame=` and `integrator=<text or ->`. | E55 chunk key | Different chunk key for items with an empty integrator. Consistent inside the code, so resume works; no I40 effect (old plans keep the old key). |
| F10 | LOW | panel builder (`systems_inputs.jl`, `systems_panel.jl`) | The energy defect of flow starts (measured 0.1 to 0.24 eps, at most 16 eps) is not stored in the panel. | E47 says recorded | The defect cannot be audited from the stored panel. |
| F11 | LOW | `run_block_systems.jl` | Error messages for OFLI or GALI on an old-kind (map) cell do not name the cell. | D127 | Harder to find the offending arm in a large plan. |
| F12 | LOW | `run_pilot_systems.jl:13`, `:33` | The panel-distance test compares only starts of the same cell. Starts are the shortest round-trip decimal text, not the exact 79-digit text. | R43 item 2 | Different cells with equal coordinates are not compared; start text may differ from the stream value in the last digit for BigFloat. |
| F13 | LOW | `run_systems_estimators.jl` (`clv_summary`, histogram) | Bin edges use floating arithmetic; a NaN angle would throw `InexactError` on the bin index and is not caught. | R39 | Only reached if a CLV angle is NaN; the pilot and failure paths normally exclude it. |
| F14 | LOW | `run_health.jl` (`_momentum_columns("linear")`) | Assumes (q.., p..) order; the y5 block-diagonal is interleaved. | y5 control | Harmless at the origin start. |
| F15 | LOW | `run_indicator_chain.jl` (`orbit_bytes` md branch), `prime_frames!` | `orbit_bytes` is recomputed per orbit for md items, not primed. | performance only | Slower planning for large plans. |
| F16 | LOW | `systems_panel.jl` (screen `G(n)`) | `G(n)` is rebuilt as `lambda * n`, losing the last bit of the compensated sum. | E46 | Ratio `r` can differ in the last bit from a direct sum; only matters at a class boundary. |

Also noted, same convention as old code: overrides of `pairing_const` in the preregistration are not read (defaults file only).

## Suspicions (not confirmed)

- `run_health.jl` `_setup_one`: `wr = wrapped && system != "linear"` changes the old linear-control path slightly. I found no input where the result differs, so I40 looks safe, but only a byte comparison of a p1 to p3 run proves it.
- The CQR sink prefix at the last row is bitwise the library value; intermediate rows divide by `n * h` in one place and the library by `st.n` in another. Equal for the stored rows I checked, not proven for every `(order, h)`.

## Checks passed

- Exponent unit: maps per step, flows per unit time; `n` counts map steps in `Tangent._orbit_body`.
- D126 and D127 thresholds, numerically: d = 4, h = 1/20, n = 200 gives pair 3.7; h = 1 gives 0.185 plus rounding term; d = 2 equals the base rule.
- CQR sink final value bitwise equal to the library; targets are first multiples of `order/2` not before the grid; the record grid never holds 0.
- Nearest-rank quantiles from exact rationals; E46, E47, E49, E50, E51, E53 streams and draws.
- `start_dec` round trip exact for BigFloat(256) and Double64 (8000 samples, 0 bad). Flow starts: `q1 = 0`, `p1 > 0`.
- Seeded frames: first-k-columns property holds, including `_orthonormalize` in `T`.
- OFLI s = 0 term matches the library `ofli_total` and `ofli_initial`.
- I40: block text is sorted canonical; D126 keys are filtered from plan text and manifest; old chunk key and hash paths unchanged; `_dense` falls back for old types; `check_old_arm_members` runs first in `plan_run`.
- Pilot start rule and prefix consistency.
- Overflow and NaN: failure rows blank the series (indicator path), thresholds use the element-type eps.
