# Review 5, module Experiments, Amendments D125 to D129 (code at b251d4a)

Scope: independent read of the spec from "Sixth scope of the module" to the end, the D125 section of `schema/run-store.md`, and `src/Experiments/systems_*.jl`, `run_systems_*.jl`, `run_block_systems.jl`, `run_plan_systems.jl`, `run_pilot_systems.jl` plus the D125 hooks in `run_plan.jl`, `run_health.jl`, `run_campaign.jl`, `run_groups.jl`, `run_backend.jl`, `run_manifest.jl`, `run_store.jl`, `run_resume.jl` and the library functions they call. Tests, `verify/`, stage 02 and 03 outputs and earlier reviews were not read. Findings were reproduced with scratch scripts on a small fixture (228 items, 88 chunks: Y3, chain N=3 ring, F3 with Leapfrog and KahanLi 8, Float64 and Double64, SALI/FLI/MEGNO/GALI/OFLI, cqr, clv, controls).

Counts: CRITICAL 0, HIGH 1, MEDIUM 2, LOW 10.

## Findings

| Id | Sev | Where | Finding | Spec | Failure scenario |
|----|-----|-------|---------|------|------------------|
| F1 | HIGH | `run_systems_estimators.jl`: `_md_clv_run`, `_clv_pilot`, `ClvGinelli(...; h = h)` | The clv path takes `h` as a Float64 from `_md_setup`, not the exact step rounded once to T. `pilot_lambda` is `Float64(G/n)/h` (two roundings), not one division `Float64(G/(n tau h))`. | D129: exponent = G(n) / (n tau h) in one division in T; Compute: "h is passed as the exact step" | Double64 flow clv item: `lambda_fwd` differs from the exact-h reference by about 3.5e-18. `pilot_lambda` differs from the one-division form in 7 of 48 tested values, including Float64 with h = 0.03, tau = 3. Stored clv exponents and pilot values are not bit-reproducible against the D129 rule. The QR item exponents are correct (0 differences). |
| F2 | MEDIUM | `check_systems_plan`, arm with `orbits = "controls"` | For controls the check uses `dmin = 4` (no selected cells) and never compares an integer `vectors` with the control's own d. | R37 plan-time refusal of `vectors` above d | `vectors = 6` is refused with "6 exceeds d = 4 of a selected cell" even when every control has d >= 6; the opposite case (vectors above a control's d) is not checked. |
| F3 | MEDIUM | `prime_frames!` (`is_md_item(it) && continue`, called from `run_session.jl:38`), `_md_ind_run` | The OFLI frame check (`check_ofli_frame`) is skipped at campaign start for md items and runs only at compute time, throwing ArgumentError inside a parallel region. By code reading, not a live reproduction. | R37 item 1: refusal at campaign start | An OFLI item whose frame violates the check is accepted by the plan, then fails mid-campaign inside a task after earlier chunks were written. |
| F4 | LOW | `_y5_map` | The control map is built inside `setprecision(BigFloat, 256)`, so at `bigfloat_bits = 1024` the eigenvalue blocks are 256-bit. | I41 (element type precision) | Confirmed: entry precision 256 against 1024. Control error floor at 1024 bits is set by 256-bit data. |
| F5 | LOW | `drift_flag` | Flags NaN-blanked rows (`!(abs <= bound)`); the base `_drifted` does not. | R40 diagnostics | Confirmed: true against false on the same blanked row. A failed row is reported as drift. |
| F6 | LOW | `_launch_capacity` for md exponent items | Uses `reducer = 256` bytes instead of the E62 reducer bytes. d = 4: E62 gives 136, code 160 (reducer plus monitor) against 256; at d = 24 the reducer is 480. | D125r, E62 | Capacity per orbit is 3016 against 2896 for f3: launch sizing disagrees with E62 by a fixed amount at d = 4 and by more at large d. |
| F7 | LOW | `_check_integrator` | Accepts an `id` key in a cell's integrator table. | E45 (no `id`) | A panel with an `id` key in the integrator table passes validation. |
| F8 | LOW | counts in the panel record | `counts.ambiguous` includes failed points and points without a ratio (failed set is a subset of ambiguous). | E48 class counts | Ambiguous count overstates by the failed count. |
| F9 | LOW | clv record `t` | `t = [0]` is stored with the window-start state (after n_f handoffs). | I46 | Mislabeled time for the stored state. |
| F10 | LOW | `_md_energy!`, `drift` energy | Energy defect is `Float64(H(x)) - Float64(H(x0))`, which quantizes at about 1e-17 for Double64 and BigFloat items. | E58 | Energy diagnostic cannot resolve defects below 1e-17 for the high-precision types. |
| F11 | LOW | `setup_check_steps` on a systems panel | Requires the base keys S, X, h4, control_elliptic and control_hyperbolic, with error "missing key" naming only the first. | R37 | A systems-only run block fails with `health.setup_check_steps.S: missing key` although those keys mean nothing there. |
| F12 | LOW | manifest `systems[cell].integrator`, estimator `text` | Several integrators are joined with " | "; estimator text uses the "indicator." key prefix. | E55 | Text form differs from the single canonical item text; parsers must split. |
| F13 | LOW | `run_backend.jl` note | The R41 note is replaced by the K19 note when an `auto` record exists at another thread count (code reading). | R41 | Backend note missing the R41 sentence in that case. |

## Suspicions (not confirmed)

- S1: `matrix.jl` (all kinds, modes, methods, tau 1 and 3, 13 integrators, three precisions): only failures were L3 on the chain at tau = 3, `NumericalHealthError: orthogonality = 4.5e-11 (threshold 1.9e-11) at step 48` in Float64, and similar in BigFloat. Recorded as failures, not crashes, so handling is correct; whether L3 at tau = 3 should pass the orthogonality threshold on the ring and open chain is not decided by the spec text I read. Possible threshold too tight for L3 without reorthonormalization every step.
- S2: Screening computes G as `Float64(lambda)*n` and `lam = G/(scr_steps*h)`, two or three roundings. Tested at tau = 1, N = 3000: 0 of 200 differed. May differ at tau > 1.
- S3: Divisor `est.n*scale` versus `(n*tau)*h` ordering for tau = 3.
- S4: A pilot-internal QR failure is counted as "run", not "pilot".
- S5: Histogram index may reach the "above" cell for v just below hi (floating-point edge).
- S6: A NaN theta would raise a non-health exception.
- S7: Off-by-one in the "1000 M pairs" refusal.
- S8: Controls in wrapped mode on the linear system have inconsistent s in capacity.
- S9: Warm-up of clv items runs full clv orbits.

## Checks passed

- Panel byte-identical at ntasks 1, 3, 8 with chunks nothing, 5, 64, including the pool sidecar.
- Fixture campaign stored datasets bitwise equal at 1 and 4 threads.
- Resume after deleting chunks 5, 17, 40, 58, 61 with 2 threads: identical files and identical clv failure counts (chunk 58: pilot 2; 59: pilot 1; others 0).
- I46: states equal between L5, cqr and OFLI items on F3 at common steps.
- cqr targets are the first multiples of m with merged duplicates (16 rows).
- Root attributes `exponent_unit`, `step_time`, `frame`, `integrator`, `integrator_name`, `integrator_order` and the cqr `series` `columns` attributes match R40; `diagnostics/energy` has NaN threshold and first_exceedance_step 0.
- R41 backend table: `auto` resolves to cpu with the sixth reason and note; `cpu` gives an empty reason.
- Frames: k-column frame equals the first k columns of the d-column frame (Float64, Double64); label "a" differs from "b".
- Pilot runs and reports the cost table.
- Control errors within control_const/N (0.056 bound against realized 2e-3).
- Manifest keys `systems.s` per mode (flow: lifted only), `integrators` nominal order, `frames`, `exponent_unit` present; chunk key contains `frame=`, `vectors=`, `integrator=-` for map cells.
- Pair threshold 37/(1 x 0.05) + R_sum = 740.0000000000015, as D126.
- QR item exponents follow D129 exactly (0 differences against the one-division reference).

Skipped: device and GPU paths, L2 and L9, the BigFloat setup check, full-size K24 calibration; tests, `verify/`, stage 02 and 03 outputs and earlier reviews (not read, by instruction).
