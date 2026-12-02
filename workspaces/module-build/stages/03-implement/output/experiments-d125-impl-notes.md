# Implementation notes: experiments, Amendments D125 and D126 (module-build stage 03), PARTIAL

Julia 1.13.2, 4 threads. Nothing committed. Tests untouched (`git diff 6211662 -- test/` empty). Stage 03 is NOT complete: see "Not done".

## Result table

Runs of the scratch runner (helpers plus the named files, not the package suite). Last full run was before the final edits listed under "Fixed after the run".

| Files | Pass | Fail | Error |
|-------|------|------|-------|
| ex_d125_a (golden) | green at the earlier run | 0 | 0 |
| ex_d125_panel | 625 | 1 (reading, see below) | 0 |
| ex_d125_grammar | 32 | 1 (test bug 1) | 0 |
| ex_d125_items | 1053 | 109 | 3 |
| ex_d125_store | 41 | 3 | 3 |

Not run at all: ex_d125_est, ex_d125_ref (only as helper), the whole experiments suite, package suite, Aqua, JET, layering, coverage, bench.

## Files

New in `src/Experiments/`: `systems_streams.jl`, `systems_inputs.jl`, `systems_build.jl`, `systems_panel.jl` (panel builder, scheme systems), `run_block_systems.jl` (grammar of the new kinds), `run_plan_systems.jl` (items, E55 text), `run_systems_record.jl` (record path, diagnostics, memory, manifest). All under 400 lines. Changed: `Experiments.jl`, `inputs.jl`, `panel.jl`, `run_block.jl`, `run_indicator.jl`, `run_plan.jl`, `run_record.jl`, `run_health.jl`, `run_campaign.jl`, `run_indicator_chain.jl`, `run_groups.jl`, `run_manifest.jl`, `run_backend.jl`, `_config/numerics-defaults.toml` (`pairing_const = 37`, `control_const = 56`).

## Design in one page

Systems panel: seeded screening by Benettin, class bits, cell quantile, draw, subset D, controls. Run block: tables `integrator` and `estimator`, arm keys `cells`, `vectors`, `frames`, `integrators`, `estimators`. Items carry `start` (comma text), `frame`, `integrator` (`""` for maps, so it is a valid Dict key; the E55 line is omitted when empty). Item text E55 per spec. All new items run on CPU; `auto`/`gpu` record `FALLBACK_REASONS[6]`. `d` and `k` become type parameters at one function barrier. Diagnostics: pairing threshold `pair_const/(n tau h) + d*sum_threshold`; control tolerance `control_const/(N tau h) + 64 d eps max(1,|exact|)`.

## Readings implemented

- `eps_pair` and `eps_sum` on a `Vector{Float64}` are provided in `Experiments` as qualified methods `Diagnostics.eps_pair(::AbstractVector)` and `Diagnostics.eps_sum(::AbstractVector)` (D125l calls them through EX). Choice for the owner to confirm: they could live in `Diagnostics`.
- Integrator ids in an arm list are checked loosely at read time, so an unknown id yields the message naming `integrators` or the id key.
- A grid error used to precede the cqr horizon error; the grid is now read after the estimator tables.
- An estimator used by no arm is refused at plan time (after the panel-dependent checks). An integrator used by no arm is allowed: the tests define `lf` and `kl` for blocks that use only `lf` (ex_d125_items.jl:215), contradicting a strict reading of R35 item 4.
- U1 to U14 and inconsistencies 3 to 5: readings not recorded here; not completed (see Not done).

## Not done

- `cqr` and `clv` estimators (R38, R39, E59 to E62): `_run_md_item` throws "not implemented" for items with a kind. ex_d125_est.jl not run.
- Indicator specs on new systems (D125m: tangent GALI, OFLI, SALI, FLI, MEGNO columns): items are planned, not recorded.
- Pilot for new kinds (`pilot.clv_window`, `clv_transients`), sidecar and pilot cost rows; `schema/run-store.md` note.
- Orbit group attributes `@system`/`@ic` check (ex_d125_store.jl:60) not resolved; D125q errored earlier on the `Nothing` integrator, then a key lookup.
- Whole suites, Aqua, JET, layering, coverage, bench, performance numbers, `src/Experiments/CONTEXT.md` line, docstring/docs audit, function-length audit.

## Fixed after the last run (not re-run)

Direction/eps in a new-kind arm now refused (was checked on the wrong dict); integrator `""` for maps; unused-integrator error removed; unused-estimator moved to plan time; grid read after estimators; loose arm id lists. Earlier 7 grammar-case failures (59 of 66 ok) should now clear.

## Tests believed wrong

1. `ex_d125_grammar.jl` "seed above generator range" (line 73 assertion `isempty(bad)`): `2^64` is `0` in Julia Int64, a valid seed.
2. `ex_d125_helpers.jl:360` `join(it.start, ",")` vs `:373` `split(it.start, ",")`: a String joined gives char-separated text, a vector cannot be split. Fails ex_d125_items.jl:76 and :77 for every item (102 failures). `it.start` must be a String (E55, store test `raw[...@ic] == it.start`).
3. `ex_d125_items.jl:188` `symp_threshold(4.0, T, d)` passes Int `d` as M, giving threshold 0 and an unsatisfiable `:symp` flag test at :193-196 (6 failures). Implemented the (d/2)^2 form.
4. `ex_d125_items.jl:85`: the chain-origin control (system `chain`, arm `ctl`, frame `a`) keeps its hash when arm 1 changes frame, so `!any(in(base), h2)` cannot hold.
5. Possible: ex_d125_panel.jl:201 expects `lambda_q` key count equal to number of cells (3); got 2, my manifest writes the key only when defined (ex_d125_ref.jl:99 expects it absent when undefined). Not confirmed.
6. Possible: ex_d125_store.jl:60 and ex_d125_est.jl:126 read `raw["orbits/N/@attr"]`; `_d86_raw` keys group attributes as `orbits/N@attr`. Not confirmed.
7. ex_d125_store.jl:144 needs `ex_small_run` from ex_store.jl (my scratch runner lacks it; fine under runtests).
