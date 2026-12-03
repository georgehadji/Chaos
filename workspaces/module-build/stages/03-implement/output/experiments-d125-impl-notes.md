# Implementation notes: experiments, Amendments D125 and D126 (module-build stage 03)

Julia 1.13.2, 4 threads. Code state: commit a7567a9 plus the two fixes of 2026-12-02 (below). Tests: the only edits since 6211662 are the two stage 02 correction rounds D125 (2026-11-23 and 2026-12-02, owner approved; test plan). Stage 03 is complete (2026-12-03): full package suite green after one further owner-approved test fix (see "Closing run").

After the second correction round (2026-12-02): grammar 33 / 0 / 0, panel 626 / 0 / 0, items 1574 / 0 / 0, store 63 / 0 / 0, est 105 / 0 / 0, d86_grammar 468 / 0 / 0. ex_d125_a not re-run (no code or test change touches it since its 56 / 0 / 0 run).

## Result table before the second correction round (2026-12-02)

Scratch runner: the experiments helpers plus the named files, not the package suite.

| File | Pass | Fail | Error |
|------|------|------|-------|
| ex_d125_a (golden) | 56 | 0 | 0 |
| ex_d125_grammar | 32 | 1 | 0 |
| ex_d125_panel | 626 | 0 | 0 |
| ex_d125_items | 1574 | 0 | 0 |
| ex_d125_store | 52 | 3 | 1 |
| ex_d125_est | 77 | 1 | 3 |
| Total | 2417 | 5 | 4 |

Baseline of the same day before the fixes: 2412 / 9 / 4. Older files re-run after the fixes: ex_d86_run, ex_plan, ex_d94_plan, ex_device without failures; ex_d86_grammar 1 failure (test defect 9 below). Not run: the whole experiments suite, package suite, Aqua, JET, layering, coverage, bench.

## Files

New in `src/Experiments/`: `systems_streams.jl`, `systems_inputs.jl`, `systems_build.jl`, `systems_panel.jl`, `run_block_systems.jl`, `run_plan_systems.jl`, `run_systems_record.jl`, `run_systems_indicator.jl`, `run_systems_estimators.jl` (`cqr`, `clv`), `run_pilot_systems.jl`. Changed: `Experiments.jl`, `inputs.jl`, `panel.jl`, `run_block.jl`, `run_indicator*.jl`, `run_plan.jl`, `run_record.jl`, `run_health.jl`, `run_campaign.jl`, `run_groups.jl`, `run_manifest.jl`, `run_backend.jl`, `run_pilot.jl`, `_config/numerics-defaults.toml` (`pairing_const = 37`, `control_const = 56`, D126). All files under 400 lines; largest new ones 248 (`run_systems_record.jl`), 241 (`run_block_systems.jl`), 226 (`run_systems_estimators.jl`).

## Fixes of 2026-12-02

1. `run_systems_record.jl`, `_eps_pair_sum`: `eps_sum` and `eps_pair` are computed in the element type, not after a Float64 rounding; the BigFloat(256) items exceeded thresholds that scale with eps(T). Float64 unchanged. Clears items 169.
2. `run_block_systems.jl`, `check_systems_plan`: the unused-spec/estimator check runs after the per-arm checks, and the arm integrator checks (`_check_arm_integrators`) after that; new refusal of a `cqr` estimator on an arm with tau other than 1 (E59). Clears items 256 (two) and est 48.

## Quality gate round (2026-12-02)

First full package run (`Pkg.test`, `-t 4`): 1434641 pass, 2 fail, 1 error, 3 broken. Fixed:

1. JET, 12 possible errors in the new D125 code, now none: `something(exact_rational(...))` in `cell_quantile`, `systems_dsubset`, `clv_summary`; `something(...)` on a regex capture in `integrator_method` and on the integrator text in `screen_cell`; `control_exponents` no longer assigns inside a condition; `_md_setup` calls `torus_state` only through `_torus_of` (the two wrapped map types); `_md_pilot_cells` refuses a missing preregistration with an ArgumentError instead of a MethodError.
2. "No study value in the code" (`ex_run_inputs.jl` 212): the literal `1e-12` of `check_ofli_frame` is replaced by the sine test of the library's OFLI `check_frame` (sine against the field above `8 effective_eps`).
3. The experiments suite did not load in the package run: `ex_d125_helpers.jl` used `Random` (`randperm`, `shuffle`), absent from the test target. A first fix added `Random` to the test target; the second package run then failed `an_p3_dispatch.jl` 105, which pins the test target (D112). Owner chose "Load via StableRNGs": `Project.toml` is back to its earlier state and the helper reads `using StableRNGs.Random: randperm, shuffle` (stage 02 addendum in the test plan).

Second full run (`Pkg.test`, `-t 4`, `--code-coverage=@src/Experiments`): 1437782 pass, 1 fail (`an_p3_dispatch.jl` 105, fixed by item 3), 0 error, 3 broken (earlier modules). Quality 12 / 12 (Aqua, JET clean), layering 2 / 2, experiments 12428 / 0 / 0. Line coverage of `src/Experiments`: 98.1% (4863 of 4958); new D125 files 88.7% (`run_pilot_systems.jl`) to 100%.

## Performance (bench/experiments.jl, D125 section; arrowlake-s, Julia 1.13.2, single orbit)

| Entry | Median | ns per orbit-step |
|-------|--------|-------------------|
| screening point froeschle d = 4 (Benettin, 20000 steps) | 3.22 ms | 161 |
| screening point henon_heiles d = 4 (Leapfrog DKD 0.0625, 20000 steps) | 1.78 ms | 89 |
| run item froeschle d = 4 (L5, k = 4, 1e5 steps) | 70.0 ms | 700 |
| run item henon_heiles d = 4 (L5, k = 4, 1e5 steps) | 58.9 ms | 589 |
| cqr item henon_heiles (order 2, k = 4, 2000 steps) | 0.315 ms | 157 |
| clv orbit froeschle d = 4 (pilot 60, window 40, n_f = n_b = 30, 160 steps) | 0.160 ms | 1000 |

Screening and run-item loops allocate nothing; `cqr` allocates 2011 times per call, `clv` 1539. No D125 budget exists (the study budget lines are the study's, D53 R9); the indicator kind on the new systems and the KahanLi integrator are not benchmarked.

## Readings implemented

- `eps_pair` and `eps_sum` on a vector are qualified methods `Diagnostics.eps_pair(::AbstractVector)` and `Diagnostics.eps_sum(::AbstractVector)` defined in `Experiments`. For the owner to confirm: they could live in `Diagnostics`.
- Error precedence for a block with several defects (R35, R37): indicator checks of the arms, then the unused spec or estimator, then the arm integrators.
- E59 "tau = 1 only" is checked at plan time over every tau of an arm that uses `cqr`.
- E60: the pilot spectrum is used unsorted; a non-positive gap is the pilot error (as the test's synthetic case [0.3, 0.3, -0.3, -0.3] expects).
- An integrator used by no arm is allowed (the tests define `lf` and `kl` for blocks that use only `lf`, ex_d125_items.jl:215).
- All new items run on CPU; `auto` and `gpu` record `FALLBACK_REASONS[6]` (R41).

## Tests believed wrong (applied in the second stage 02 correction round)

Applied 2026-12-02 after owner approval; the applied fixes are recorded in the test plan ("Correction round D125, second"). Item 7 was fixed with three chaotic hh1 starts and `pilot_handoffs = 1000`.

| # | Test (line) | Finding | Proposed fix |
|---|-------------|---------|--------------|
| 1 | grammar 132 | case "clv pilot window missing" expects `plan_run` to refuse; est 116 to 118 and 162 plan and run clv campaigns without `clv_window`, and R43 item 2 puts the requirement at the pilot (`md_pilot_items` refuses) | move the case to D125t (`run_pilot` refuses naming `clv_window`) or drop it |
| 2 | store 7, 14 | the backend campaigns differ in the block's `backend` request, so the block, plan, config and prereg hashes and `@backend_request` differ by design; every dataset is equal | add `"@backend_request", "@plan_sha256", "@config_sha256", "@prereg_sha256"` to the skip list |
| 3 | store 144 | the fixture prereg carries the old `ex_block()`; the pilot reads cells (energy, window) from the prereg's systems panel block | `ex_write_prereg_run(path, ref.fx.run; panel = d125_block(D125_FA))` |
| 4 | est 60 | `resolve_run_backend(req::String, "Float64", item; kind)` matches no method | `EX.resolve_run_backend(Symbol(req), Float64, "cq2"; threads = 4, kind = "cqr")` |
| 5 | est 55 | with its single chunk failing the run status is "stopped: failed chunks" (est 162 already accepts both) | accept both statuses |
| 6 | est 112 | `d125_clv_ref` takes `(lam, spec, tau, h)`, the cases are `(spec, lam, tau, h)` | swap the arguments in the call |
| 7 | est 115, 153 to 166 | orbits 7 and 8 fail with "pilot": the hh1 starts (E = 1/12, mostly regular) have non-positive gaps even at 5000 handoffs, so they are not the chaotic F3 starts the comment says | genuinely chaotic hh1 starts (higher energy) and a pilot long enough for an ordered spectrum |
| 8 | est 153 | `ckpt` and `store` runs differ in spec text attributes and hashes and resident bytes by design (the spec includes `block` and `storage`); no dataset differs | compare datasets and result attributes, not the whole-file sha |
| 9 | d86_grammar 150 | case "tangent: unknown member" uses GALI, a valid member since D125 R37 | another unknown member, e.g. `XYZ` |

## Closing run (2026-12-03)

- The first full package run after the item 3 change (code at f8a3404) stopped the experiments suite at load: `ex_d125_golden_fn.jl` line 3 still read `using SHA, Random`. Owner approved the one-line test fix (`using SHA`; test plan addendum of 2026-12-03). Full `Pkg.test` (`-t 4`): 1437783 pass, 0 fail, 0 error, 3 broken (earlier modules); quality 12 / 12, layering 2 / 2, experiments 12428 / 0 / 0.
- `src/Experiments/CONTEXT.md` file table rows for the ten new files; every exported D125 name has a docstring. Size audit: files at most 400 lines (`run_indicator_record.jl` is 400, unchanged by D125), no function over 50 lines among the changed files, no `@fastmath`.
- `schema/run-store.md`: section "Added by Amendment D125" written (R40; D125v lists it under stage 05, done early). Names checked against the code and the passing tests.

## Open for the owner (not blocking stage 03)

- `cqr` series columns hold the library's `propagate_cqr_series` values as the tests require (est 36); the spec wording ("per unit time", "running maximum") is not checked against them. To settle at stage 04.
- `eps_pair` and `eps_sum` on a vector live in `Experiments` (could move to `Diagnostics`).

## Third correction round (2026-12-03)

Status: complete. Full `Pkg.test` (`-t 4`, 56m46s): 1437896 pass, 0 fail, 0 error, 3 broken (pre-existing: integrator-catalog 2, weighted-birkhoff 1); experiments 12541 pass; quality (Aqua, JET) 12 pass; layering 2 pass.

Fixes (src/Experiments unless stated):

| Finding | Fix | file:line |
|---------|-----|-----------|
| C1 + H4 | `cqr` items run the library loop `Lyapunov._cqr_run` with a `CqrSink` (own `_record!` method): running maximum of the defect E over every Q-step, a row only at a target with `lambda_j = l_j / (n h)` (the library's division) and `orth` = running maximum; the last row equals the final lambda bitwise; memory no longer grows with the horizon | run_systems_estimators.jl:5-70 |
| C1 (support) | `@noinline` on `_emax` in the Lyapunov layer: with a different series sink the compiler fused `Q'Q` differently and the defect differed by 1e-16 absolute on 2 of 3 k = 1 items (est 43); out of line it is one compiled body, bitwise equal in every context. No result other than E/Emax is touched | src/Lyapunov/continuous_qr.jl:76 |
| H1 | exponents divided by `h` only (`scale = h`), also in the pair/sum series; pilot spectrum `./ h`. Thresholds unchanged: D126 pair bound still `C / (n tau h)` with n handoffs of the first grid step | run_systems_record.jl:183, run_systems_estimators.jl:102 |
| H2 | chunk key of every item on a new system kind carries `vectors=<k>`; keys of existing studies unchanged | run_plan.jl:216 |
| H3 | manifest `defaults` drops `pairing_const` and `control_const` when no item is on a new kind | run_manifest.jl:71 |
| H5 | `backend_table` passes kind `"md"` for every new-kind item (tangent spec included) so gpu/auto resolve to the CPU with `FALLBACK_REASONS[6]` | run_backend.jl:54 |
| docs | `schema/run-store.md` cqr `series` row: exponents per unit time, `orth` running maximum | schema/run-store.md:158 |

Test counts (scratch runner, env05, `-t 4`): ex_d125_a 56, grammar 33, panel 626, items 1574, est 123 (D125n 72, D125o 27+24), store 54 (D125t has 1 error only because the scratch runner lacks the helper `ex_small_run`; it runs in the full suite), fix3 95 (H1 80, H2 10, H3 2, H4 1, H5 2), ex_d126_bounds 683. Total 3244 pass, 0 fail, 1 scratch-helper error.

Audit: files at most 400 lines (run_plan.jl 390, run_systems_estimators.jl 246), every changed function under 50 lines, no `@fastmath`, compensated summation untouched (the sink reads the library's own `_totals(acc)`), `git diff -- test/` shows only the round-3 changes (est.jl, runtests.jl). `src/Experiments/CONTEXT.md`: no file role changed.

Deviations: the one-line library change (`@noinline _emax`) is outside src/Experiments; reason above. Test ex_d125_items.jl:139 still reads `direct ./ (it.tau * h)`, holds only because that fixture has tau = 1 (the plan's note 2); not edited.

Docs vs code inconsistencies: spec D126 wording "N tau h" with N handoffs vs the exponent unit now `h` only (consistent, since the reducer value is per map step); test plan reading U13 ("l stored as exponent") was wrong, superseded by R38 item 1.
