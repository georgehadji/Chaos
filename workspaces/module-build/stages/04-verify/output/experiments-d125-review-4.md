# Review 4, module Experiments, Amendments D125 to D128 (code at a8c726b)

Scope: spec from "Sixth scope of the module" to the end (D125, D126, D127, D128); the four files changed since 5e7144f, `systems_*.jl`, `run_systems_*.jl`, `run_block_systems.jl`, `run_plan_systems.jl`, `run_pilot_systems.jl`, the D125 hooks in `run_plan.jl`, `run_health.jl`, `run_campaign.jl`, `run_groups.jl`, `run_backend.jl`, `run_manifest.jl`, the library calls they make, and `schema/run-store.md` D125 section. Scratch runs `scratchpad/review4/t1.jl` to `t6.jl`. Independent: no tests, stage 02 or 03 notes, or earlier reviews read. No campaign run, so I40 (byte identity of existing studies) is not independently verified.

Counts: CRITICAL 0, HIGH 0, MEDIUM 6, LOW 7.

## Findings

| Id | Sev | Where | Finding | Spec | Failure scenario |
|----|-----|-------|---------|------|------------------|
| F1 | MEDIUM | `run_block_systems.jl:9` (`_RB_ID`), used by `_rb_arm_new!` for `cells` and `frames` | The panel accepts cell ids with a hyphen (`systems_inputs.jl:161`, `^[a-z][a-z0-9_-]*$`); the arm key `cells` is parsed with `^[a-z][a-z0-9_]*$`. A cell valid in the panel can never be named by an arm. | R29 item 1 (hyphen allowed), R34 item 2 | `cells = ["y3-a"]` fails with `run block arm[1].cells[1]: must be lowercase letters, digits and underscore ... got "y3-a"` (t1.jl); a panel with cell `y3-a` builds (t2.jl) but only an arm without `cells` (every cell) can reach it. |
| F2 | MEDIUM | `systems_panel.jl:26-27` (`rethrow()`), `parallel.jl` | D128 item 1: a non-health exception stops the build "naming the cell and the point". The code rethrows the raw exception with no cell or point; with more than one task the error type depends on the task count. | D128 item 1, D128a, I42 | A bad-length point gives `DimensionMismatch: No precise constructor ...` at `nt=1` and a `CompositeException`/`TaskFailedException` with no message at `nt=4` (t4.jl). |
| F3 | MEDIUM | `run_store.jl:208` (read-back sets `failure = ""`), `run_systems_record.jl:239-248`, `run_manifest.jl:94-99` | The clv failure counts come from `o.failure`, which is not persisted in the chunk file. Entries rebuilt from files on resume (`run_resume.jl:131`) show 0/0/0 for a failed chunk; a `pending_entry` has no `clv` key. | D128 item 3, D128c, R8 | A clv chunk fails with a zero pilot gap; the session is killed and resumed; the manifest entry is `failed` with `pilot = 0, unstable set = 0, run = 0`, while the uninterrupted run reports `pilot = 1`. |
| F4 | MEDIUM | `run_systems_record.jl:94-95` (`Float64(lam[j]) / scale`) against `run_systems_estimators.jl:27` | E57: the flow exponent is the total growth divided once by tau h in the element type (h exact). QR and Benettin items round the per-step value to Float64 and divide by `Float64(h)`: two roundings plus a rounded h for Double64 and BigFloat, two divisions for Float64. The `cqr` sink divides once in T, so L5 and `cqr` convert units differently on the same orbit. | E57, I50, P127 | For BigFloat, `Float64(lam/h_exact)` and `Float64(lam)/Float64(h)` differ in 804 of 2000 random values by 1 ulp (t3.jl). |
| F5 | MEDIUM | `systems_panel.jl` (`_sys_orbit`, `_sys_cell_manifest`), `systems_streams.jl:86` | E47: the start energy defect `abs(H(z) - E)` is recorded per start and bounded by `16 eps_53 max(1, E)` (I49). The builder never computes, records or asserts it; `diagnostics/energy` is `abs(H - H(x0))`, which hides a start defect. | E47, I49, R33, R40 | A change in `energy_start` putting `p1` off the surface beyond the bound would still give a valid panel. 64 starts checked by hand: defect 2e-17, inside the bound (t2.jl). |
| F6 | MEDIUM | `run_plan.jl:213-215` (`_chunk_key`) | R35 item 2 requires `frame=<label>` and `integrator=<canonical text or ->`. Map cells have no `integrator=` part (the `-` form is missing); an unspecified `vectors=<k>` is added. | R35 item 2, R40 | A map chunk key ends `... frame=a vectors=4`; a reader built from the spec expects `integrator=-`. |
| F7 | LOW | `run_plan.jl` (`_plan_text`) | R35 item 3: a flow plan also reports time (steps times h). Nothing reports time. | R35 item 3 | A flow plan lists `steps_before` and `steps_after` only. |
| F8 | LOW | `run_systems_indicator.jl:113` | The OFLI frame check runs per item at run time (`ArgumentError`); R37 item 1 requires it before the first chunk, per distinct (precision, frame label, k, cell), refusing the start. | R37 item 1, D67, R5 item 4(e) | A frame parallel to the field would abort mid-campaign after earlier chunks are written; seeded random frames pass the 8 eps sine test in practice. |
| F9 | LOW | `run_systems_estimators.jl:117` (`clv_summary` histogram) | Cell index `floor((v - lo) / (hi - lo) * nb)`: for `v` just below `hi` the product rounds to `nb`, so the sample goes to "above". | E61 | `hist_lo = -8, hist_hi = 0, hist_bins = 10`, `theta = prevfloat(1.0)`: `log10 = -4.8e-17 < hi` lands in cell 12 (t1.jl T4). |
| F10 | LOW | `systems_panel.jl:6-9` (`_screen_G`), `:60-61` | `G(n)` rebuilt as `Float64(lambda) * n` adds 1 to 2 ulp over the compensated total. `ambiguous` counts `bits == 0`, so failed and no-ratio points are inside `ambiguous`, failed inside `no_ratio`. | E48, R33 counts | A point at a threshold can flip a class bit against an exact reference; `failed` is a subset of `no_ratio`, a subset of `ambiguous`. |
| F11 | LOW | `run_campaign.jl:176-188` | Launch capacity of md exponent items uses the base constant `reducer = 256`, not E62's R (`reducer_bytes` for Double64, d = k = 10, is 424, t3.jl). | R42 item 5, E62 | Capacity slightly overestimated for wide Double64 items; results unaffected (I24). |
| F12 | LOW | `run_systems_record.jl:253-258` (`md_estimator_entry`) | `fallback_reason` is the sixth reason even for a `cpu` request; `bytes_orbit` is from the first item although it varies with precision. | R41 items 1, 2; R43 item 1 | A `cpu`-only run records "reducer is CPU-only"; an estimator run in Float64 and Double64 reports one byte figure. |
| F13 | LOW | `run_block_systems.jl:9, 132` | Frame labels use `_rb_id`: a leading digit is refused, an underscore allowed. E56: labels of lowercase letters and digits. | E56 | Label `"1"` refused; `"a_b"` accepted and hashed as `frame=a_b`. |

## Suspicions (not confirmed)

- Angle resolution in the library: `acos(clamp(cos, 0, 1))` (`clv_backward.jl:82`) stores any theta below about 1.5e-8 as 0 or coarse (`acos(1 - 1.1e-16) = 1.49e-8`, t5.jl); with `hist_lo` below -8 the lowest cells fill with -Inf in `log10`. A clv-ginelli matter.
- BLAS and LAPACK threading in clv: `svdvals` and `qr` per orbit; bitwise independence of BLAS thread count (I48) not confirmed; clv not run at 1, 4 and all threads.
- I40: golden plans, manifests and chunks not rebuilt; the guards read (`D126_KEYS` filtered, `isempty(note)` backend rule, `md_entry!` only for items with a frame) look right.
- ClvGinelli `h` passed as `Float64(exact step)`, not the exact step; pilot and forward exponents carry a 1e-17 relative error for Double64 and BigFloat.
- y5 control block built from `log(mu)` rounded to T; deviation far below the D126 tolerance.
- y5 control drift columns: interleaved (q_i, p_i) but `_momentum_columns("linear", d)` reads the second half; the origin stays 0, no effect today.
- `systems` manifest entry only for cells with at least one drawn orbit; an empty cell has no entry (R43 says per cell id).

## Checks passed

- Screening determinism: identical class bits, Lambda_q and counts at 1 and 4 tasks (t2.jl); failed flags are `Vector{Bool}` (D128 item 1); the `dev` seed above `typemax(Int)` is accepted.
- Unit and ratio algebra: `lambda = G / (N h)`, `phi` at t = N h, `r = G(N) / G(N/back)` consistent.
- Class predicates (E49), Lambda_q exact nearest rank, D by `floor(f n + 1/2)`, pools, draw, ids, statuses (E51 to E53).
- Flow starts: pairs in order, rejections counted, 1000 M limit; start energy defect 2e-17 on 64 starts.
- Frames: first k columns of a frame equal the k-column frame (labels a, b; Float64, Double64; d = 4, 10; t6.jl).
- cqr: `CqrSink` final row equals the library `lambda` bitwise, `Emax` matches, orders 2 and 4 (t5.jl); division `total / (n h)` in T.
- Thresholds: D127 `R_sum = d * sum_threshold / h` and the D126 pair form; d = 2 base rule; maps unchanged.
- Controls: chain origin exact exponents match the tangent [[1+K, 1], [K, 1]]; every column checked, zeros included.
- Backend (R41): md kinds resolve to CPU with the sixth reason and the note for `auto` and `gpu`; `cpu` empty; old kinds unchanged.
- Manifest: D128 item 2 met; integrators text and order; estimators text, hash, budget, bytes, reason.
- Store attribute names match `schema/run-store.md` D125 section.
- Panel start text round-trips exactly (1024 bits checked).
- Threading and drift: index-write rule (`_par`) everywhere, no shared mutable state in md hot loops; drift reads momentum columns only.

Skipped: tests (by instruction), a full campaign, thread-count runs of clv and md items, a golden-record rebuild for I40.
