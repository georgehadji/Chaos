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

## Fourth correction round (2026-12-03)

Status: complete (owner: "Στάδιο 03"). Full `Pkg.test` (`-t 4`, 36m57s): 1437934 pass, 0 fail, 0 error, 3 broken (pre-existing: integrator-catalog 2, weighted-birkhoff 1); experiments 12579 pass; quality (Aqua, JET) 12 pass; layering 2 pass. Output: `scratchpad/d125-fix/full4.out`.

Fixes (src/Experiments):

| Finding | Fix | file:line |
|---------|-----|-----------|
| F1 + D127b | new `check_old_arm_members(rb)`: an `OFLI` or `GALI` member of a tangent spec on an arm of the existing kinds is refused naming the member; `plan_run` calls it before the new-kind gate, so it no longer depends on a new-kind base or arm; `check_systems_plan` calls the same function (the inline loop is removed) | run_block_systems.jl:197, 262 (call), run_plan.jl:367 |
| D127a | `diagnostic_thresholds`: `sum = d sum_threshold / h`, `pair = pair_const / (n tau h) + sum`; h = 1 unchanged | run_systems_record.jl:18-24 |
| F4 | d = 2: `sum = pair = sum_threshold` (base rule, D126c) in the same function | run_systems_record.jl:18-24 |
| F2 | `_md_ofli_initial!` applies the library's `ofli_total(final, ofli_initial(flow, x0, W0))` to the stored `OFLI.ofli`, `OFLI.ofli1` columns (running values, so each row gets the s = 0 term) | run_systems_indicator.jl:97-108, 124 |
| F5 | setup-class ids of `health.setup_check_steps` match `_RB_CLASS = ^[A-Za-z][A-Za-z0-9_]*$` (same rule as the panel, systems_inputs.jl:88); other ids keep `_RB_ID` | run_block_systems.jl:10, run_block.jl:186 |
| F6 | new `pilot_estimators(plan)` (clv at `[run.pilot].clv_window`); `md_pilot_items` uses it and `run_pilot` merges it into `ctx.specs`, which the run read at the study window before | run_pilot_systems.jl:49-60, run_pilot.jl:217 |
| F7 | `_check_arm_integrators`: the mode set of an arm is `coordinate_mode` or the inherited `primary.coordinate_mode`; `wrapped` on a flow arm refused naming `arm[i].coordinate_mode` | run_block_systems.jl:191 |
| F8 | root attribute `step_time` is `String(parse_integrator_text(it.integrator).step)` (e.g. "1/20"), not a Float64 | run_systems_record.jl:227 |

F8 readers: no reader in src or `verify/` beyond `haskey(raw, "@step_time")` (ex_d125_store.jl:58, verify/experiments-d125-misc.jl:71); `schema/run-store.md:149` already documents string "exact text of the step h", so no schema edit. `src/Experiments/CONTEXT.md` unchanged (no file role changed).

Test counts (scratch runner, env05, `-t 4`): fix4 + items together 1612 pass, 0 fail: D125F1/D127b 3, D127a 10, F2 8, F4 4, F5 2, F6 2, F7 2, F8 7; D125c 17, D125j 135, D125k 325, D125l 1032, D125m 65. Other files (second run, 1670 pass, 1 error): ex_d125_a 42 + 6 + 3 + 1 (golden, I40 unchanged), D125u 4, grammar D125b 20 + 4 and D125i 5 + 4, panel D125d 26 + 12, D125e 288 + 35 + 82, D125f 74 + 44, D125g 14, D125h 51, est D125n 72, D125o 27 + 24, D125p 16, D125q 8, D125r 10, D125s 13, store D125t 7 pass + 1 error (scratch-runner gap `ex_small_run` not defined; passes in the full suite), fix3 H1 80, H2 10, H3 2, H4 1, H5 2, D126a 202, D126b 433, D126e 48.

Audit: files at most 400 lines (run_plan.jl 391, run_block.jl and others unchanged or below), every new or changed function under 50 lines, no `@fastmath`, compensated summation untouched, `git diff -- test/` empty, nothing under `data/` touched, no commit.

Deviations: none from the spec. The F2 fix post-processes the stored columns instead of passing `x0`/`W0` into the reducer `_put!` (which has neither); values are the library's `ofli_total`, not a re-implementation. The F6 pilot window reaches the run through `ctx.specs`, because the run context reads the estimators of the plan block (study window).

Docs vs code inconsistencies: (1) `diagnostic_thresholds` docstring said "d times the sum threshold" (E58 as of D126); now D127a and the base rule for d = 2, docstring updated. (2) spec R37 and the code's old refusal message said "OFLI and GALI defined on the new system kinds only" at `check_systems_plan` (only reached with a new-kind arm); D127 item 2 makes it independent of that. (3) The dev-facing test plan row for D125l (h = 1/20) now matches D127a; no test change needed. (4) `_RB_ID` (lowercase) is the id rule for estimator, integrator, spec ids, while class ids follow the panel rule (letters any case); the spec R29 item 1 is the home of the class rule.

## Fifth correction round (2026-12-03)

Status: code complete (stage 04 review 3, findings R3-F1 to R3-F4 MEDIUM; Amendment D128). Full `Pkg.test` (`-t 4`, 37m35s): 1437988 pass, 0 fail, 0 error, 3 broken (pre-existing); experiments 12633 pass; quality 12; layering 2.

Fixes (src/Experiments):

| Finding | Fix | file:line |
|---------|-----|-----------|
| R3-F1 | `failed` is `zeros(Bool, M)`, not a `BitVector` (packed words lose writes from parallel tasks); the failed set is the same for any task count | systems_panel.jl:42 |
| R3-F2 | `_screen_points!` catches only `NumericalHealthError`; a non-finite `G` or `Gb` is also a failed point; any other exception propagates (R30 item 3, D128 item 1) | systems_panel.jl:22-33 |
| R3-F3 | `resolve_run_backend`: request `:auto` or `:gpu` on kind `md`, `cqr`, `clv` records the note `no device recorder path for the system kind` (when no K19 note is set); `backend_table` rows carry it; `stretching` and `frequency` keep reason 6 without the note (I40) | run_backend.jl:34 |
| R3-F4 | `md_manifest`: `systems[cell]["s"]` (per mode: lifted d, wrapped 2 d; a cell without items lists the modes of the plan, a flow lifted only); `integrators` entries gain `text` (canonical) and `order` (`nominal_order`); `estimators` entries gain `text`, `sha256`, `bytes_orbit` (`orbit_bytes(...).total`) and `fallback_reason` (`FALLBACK_REASONS[6]`); `chunk_entry` of a `clv` chunk gains `clv = {pilot, unstable set, run}` counts from the orbit failure texts (`clv_failure_counts`) | run_systems_record.jl:233-284, run_manifest.jl:91 |

Plans without a new-kind item are not touched (`md_manifest` and `md_entry!` act only on md items; `ex_d125_a` golden unchanged). `schema/run-store.md` unchanged (no manifest key documented there for these names).

Test counts (scratch runner, env05, `-t 4`): fix5 52 pass, 0 fail (F1 7, F2 6, F3 15, F4a 3, F4b 4, F4c 15, F4d 4); fix5 + fix4 + fix3 + ex_d125_a + items + est together 1940 pass, 0 fail.

Audit: files at most 400 lines, functions under 50 lines, no `@fastmath`, `git diff -- test/` empty, nothing under `data/` touched, no commit.

Deviations: none from the spec. Key names in the manifest are the implementation's (`text`, `order`, `sha256`, `bytes_orbit`, `fallback_reason`, `clv`).

Docs vs code inconsistencies: (1) D128 item 2 says the table per mode run on the cell; the test fixture expects `lifted` for cells on which no item runs (y3a, ch2 of the cqr arm), so such a cell lists the plan's modes. (2) The sixth reason string in `FALLBACK_REASONS` is "reducer is CPU-only" and is reused for the new kinds; the new note carries the specific cause.

## Sixth correction round (2026-12-03)

Status: code complete (stage 04 review 4, findings R4-F1 to R4-F6 MEDIUM; Amendment D129). Test counts and the full `Pkg.test` totals are in the closing paragraph below.

Fixes (src/Experiments):

| Finding | Fix | file:line |
|---------|-----|-----------|
| R4-F1 | Arm key `cells` is checked against `_RB_CELL = ^[a-z][a-z0-9_-]*$`, the cell id grammar of R29 item 1 (hyphen allowed); frame labels and the other ids keep `_RB_ID` | run_block_systems.jl:10, 130 |
| R4-F2 | `_screen_points!`: an exception that is no `NumericalHealthError` is thrown again with `screening of cell <id>, point <j> failed: <original text>`; `_screen_error` keeps the type of `DimensionMismatch` and `ArgumentError` (the fifth-round test F2 reads the root as `DimensionMismatch`), any other becomes `ErrorException`. Health errors and non-finite values still mark the point failed (D128) | systems_panel.jl:12-14, 36 |
| R4-F3 | `clv_failure_counts` counts the `failure_reasons` texts of the chunk file (`numerical health error: ...` is the text `nonfinite_reasons` writes per failed orbit), not `o.failure` in memory; `md_entry!` writes `clv = {pilot, unstable set, run}` for every chunk whose key holds ` kind=clv ` (pending: all 0, rebuilt entry: from the file). No new attribute, no schema change | run_systems_record.jl:233-249 |
| R4-F4 | `_md_store!`: every exponent column is `(sum + comp) / (n * h)` in the element type (one division, `h = integrator_step(T, ...)` rounded once, `n = est.n`), then `Float64`; eps_pair and eps_sum use the same vector. `_md_run` passes `h` in `T` (`one(T)` for a map: bit-identical, I40). Written as a broadcast on the `SVector`, so the hot loop stays allocation free (D125k) | run_systems_record.jl:86-100, 184 |
| R4-F4 (cause) | `start_vector(T, text)` read the shortest decimal text of the binary64 start in `T`, so Double64 and BigFloat(256) items started from a different point than the binary64 start (1e-17 off). Now `T(parse(Float64, text))`: the binary64 start widened exactly (spec, Compute 3: "every precision of a study widens the binary64 start exactly") | systems_build.jl:49 |
| R4-F5 | `_energy_defect`: per flow start `abs(H(z) - E)` at 256 bits rounded once, stored as `energy_defect` in the panel orbit entry; above `16 eps_53 max(1, E)` the build is refused naming orbit and cell (I49). Orbits of map cells unchanged (I40) | systems_panel.jl:67-84 |
| R4-F6 | `_chunk_key`: an item of the new kinds always carries ` integrator=<text>` and ` integrator=-` on a map (D129 item 2); the key of an old item is unchanged (I40) | run_plan.jl:216 |

Deviations: none from the spec. The `start_vector` change goes beyond the six findings; it was needed for D129a on Double64 and BigFloat(256) and follows the spec sentence quoted above.

Docs vs code inconsistencies: (1) D128 item 3 and `schema/run-store.md` speak of failure counts from the "orbit failure texts"; the file holds them only as `failure_reasons` per chunk, which is what is used now. (2) The key name `energy_defect` of the panel orbit entry is the implementation's; neither the spec nor `schema/run-store.md` names it (the test searches by value). (3) The spec text of E55 says each component of `start=` is the decimal text, while the same spec says the run widens the binary64 start; the code now follows the second (the decimal text is the shortest text of the binary64, so both agree for Float64). (4) `src/Experiments/run_systems_estimators.jl:102` (clv exponents) still divides `Float64(lambda) ./ h`; D129 item 1 names the exponent columns of a flow item (QR, Benettin) and the `cqr` sink, and the clv tests pass, so it is untouched (see open points).

Test counts (scratch runner, env05, `-t 4`): fix6 F1 4, F2 6, F3 14, F4a 22, F4b 11, F5 8, F6 60 (125 pass, 0 fail); fix6 + fix5 + fix4 + fix3 + ex_d125_a + items + est + store + panel together 2745 pass, 0 fail, 1 error (D125t needs the scratch-missing `ex_small_run`). Two regressions found on the way and fixed: the first F4 version allocated in the hot loop (D125k, `Val(k)` of a runtime value; now a broadcast on the `SVector`), and the first F2 version changed the exception type that fix5 F2 reads (see `_screen_error`). Full `Pkg.test` (`-t 4`, 53m41s): 1438113 pass, 0 fail, 0 error, 3 broken (pre-existing); experiments 12758 pass; quality 12; layering 2.

Audit: no `@fastmath`, `git diff -- test/` empty, nothing under `data/` touched, no commit.

## Seventh correction round (2026-12-04)

Status: code complete (stage 04 review 5, findings R5-F1 to R5-F3; Amendment D130 items 1 to 4). Test counts and the full `Pkg.test` totals are in the closing paragraph below.

Fixes (src/Experiments):

| Finding | Fix | file:line |
|---------|-----|-----------|
| R5-F1 (D130 item 1) | `_clv_pilot` takes `hT`, the exact step rounded once to `T` (`integrator_step(T, ...)`, `one(T)` for a map), and returns `Float64((sum + comp) / ((n_p tau) hT))`: one division in `T`, the integer product `n_p tau` first, the compensated total of the reducer. `pilot_lambda`, the gaps, n*, n_f, n_b and the unstable set derive from it | run_systems_estimators.jl:99-104, 135-136 |
| R5-F1 (D130 item 2) | `ClvGinelli(...; h = hT)`: the step given to the covariant-vector run is the exact step in `T`, never `Float64(h)`. The library is unchanged (its `lambda_fwd` keeps total / (n_s tau) / h in `T`) | run_systems_estimators.jl:139 |
| R5-F2 (D130 item 3) | `check_systems_plan` takes the `(id, d)` of each control as an optional third argument (`plan_run` builds it from the bases with `cellid == "controls"`); an arm with `orbits = "controls"` compares an integer `vectors` with each control's d and refuses with `arm[i].vectors: <v> exceeds d = <d> of the control (orbit <id>)`; arms that select cells keep R34 item 2 | run_block_systems.jl:214, 229-235; run_plan.jl:369 |
| R5-F3 (D130 item 4) | `prime_frames!` no longer skips the md items: `check_md_ofli_frame!` runs `check_ofli_frame` once per (precision, frame, k, orbit) for a tangent spec with the member `OFLI`, before the first chunk, and throws `ArgumentError("indicator spec `<id>`, member OFLI, orbit <orbit>: ...")`. The check inside `_md_ind_run` is removed (it ran inside a parallel task) | run_record.jl:265; run_systems_indicator.jl:108-127 |

Deviations: none from the spec. `_clv_transients` still receives the binary64 step (n* is a BigFloat ceiling of `c / (gmin tau h)`; D130 does not name it).

Docs vs code inconsistencies: (1) the plan-time check of `vectors` for an arm without cells used a fixed 4 (R34 item 2 gives no d for controls); now resolved by D130 item 3, but `src/Experiments/CONTEXT.md` still lists `check_systems_plan(rb, cells)` with two arguments. (2) `_md_setup` still returns `h` as Float64 (used by the thresholds and `_clv_transients`); only the clv path and `_md_store!` take `T`-valued steps, so two representations of h coexist.

Test counts (scratch runner, env05, `-t 4`): fix7 F1a 12, F1b 11, F2 9, F3 6 (38 pass, 0 fail); fix7 + fix6 + fix5 + fix4 + fix3 + ex_d125_a + items + est + store + panel together 2783 pass, 0 fail, 1 error (D125t needs the scratch-missing `ex_small_run`). Full `Pkg.test` (`-t 4`, 53m58s): 1438151 pass, 0 fail, 0 error, 3 broken (pre-existing); experiments 12796 pass; quality 12; layering 2.

Audit: no `@fastmath`, `git diff -- test/` empty, nothing under `data/` touched, no commit.

## Eighth correction round (2026-12-04)

Status: code complete (stage 04 review 6, findings R6-F1 to R6-F4; Amendment D131 items 1 to 4). Full `Pkg.test` totals are in the closing paragraph below.

Fixes (src/Experiments):

| Finding | Fix | file:line |
|---------|-----|-----------|
| R6-F1 (D131 item 1) | `_md_clv_orbit` passes `angle_sets = (U, sort!([d + 1 - i for i in U]))` with `U = collect(tr.U)` (ascending by construction): exactly the unstable set and its mirror, prefix or not; `unstable_count` stays `length(tr.U)` | run_systems_estimators.jl:140-142 |
| R6-F2 (D131 item 2) | `_screen_G` returns `Float64(sum + comp)` of the Benettin reducer (compensated total rounded once), no longer `lambda * n`; `lam = G ./ (N h)` and `r = G(N) / G(Nb)` in `screen_cell` then follow from the totals | systems_panel.jl:5-10, 52-54 |
| R6-F3 (D131 item 3) | `check_systems_plan`: a `gali_k` of a spec on an arm with `orbits = "controls"` is compared with the d of each control; message `indicator `<id>`.gali_k: <k> exceeds d = <d> of the control (orbit <id>)`; arms that select cells keep the rule with `dmin` | run_block_systems.jl:253-261 |
| R6-F4 (D131 item 4) | `plan_run` refuses an item of a `clv` estimator whose `orthonormalizer` is `L6` at a precision other than Float64 with an `ArgumentError` naming the estimator, L6 and the precision, in the same pass as the existing method L6 rule (before chunks are built, nothing written) | run_plan.jl:383-388 |

Test helper change (the one the test plan proposes, D131 item 2): `test/experiments/ex_d125_ref.jl` `d125_ref_screen`, inner `G(n)`: `Float64(only(...lambda)) * n` replaced by `f = ex_Tg.reducer_final(r, st[1]); return Float64(only(f.sum) + only(f.comp))`. No other test file changed.

Deviations: none from the spec.

Docs vs code inconsistencies: (1) `src/Experiments/CONTEXT.md` still lists `check_systems_plan(rb, cells)` with two arguments (the third, `controls`, is from D130). (2) The L6 rule of `run_plan.jl` reads `it.method`, which for an estimator item is the estimator id, so the refusal depends on the estimator table of `rb.raw`; the existing method rule and the new estimator rule are two loops with two messages.

Test counts (scratch runner, env05, `-t 4`): fix8 48 pass, 0 fail (all four testsets F1 to F4 green); fix7 38; fix6 + fix5 + fix4 + fix3 + ex_d125_a 368; items + est + store + panel 2377 pass, 0 fail, 1 error (D125t needs the scratch-missing `ex_small_run`).

Full `Pkg.test` (`-t 4`, 51m46s): 1438199 pass, 0 fail, 0 error, 3 broken (pre-existing); experiments 12844 pass; quality 12; layering 2.

Audit: no `@fastmath`, `git diff -- test/` holds only the `ex_d125_ref.jl` helper change above, nothing under `data/` touched, no commit.
