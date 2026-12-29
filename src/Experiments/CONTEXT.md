# Experiments

Study inputs built from a frozen preregistration, and the study runner. First scope (decision D49): the orbit panel of a study, read by study/02 and then study/03. Second scope (decision D53): the run plan, the chunked and resumable executor with health checks, the run store (one HDF5 file per chunk), the manifest, the pilot and the command-line entry point `bin/chaoslab.jl` (panel, run, pilot). Third scope (decision D86): the six kinds of chaos indicator (tangent chains, pairs, stretching numbers, windowed frequency, phase advance, weighted Birkhoff) recorded by the same runner, store, manifest and pilot. Fourth scope (decision D94): the panel builder in rounds (random screening points, draws without replacement across rounds, subsets D and D_B) and the run block in rounds (release keys, round log and its guard). Sixth scope (decision D125, corrections D126 to D131): the panel builder of the scheme `systems` and the runner for the Froeschle map, chains of coupled standard maps and the Henon-Heiles flow as the one-step map of an integrator (full spectrum, the indicators of M4, continuous QR, covariant vectors); these kinds run on the CPU, a device request falls back with the recorded reason. Imports Foundation, Systems, Tangent, Lyapunov, Diagnostics and Indicators; nothing imports it. The panel builder is CPU only (class assignment must be bit-identical); the recorder of the runner runs on the CPU, and on the device for the eight kernel-path methods (L1, L2, L3, L4, L4b, L5, L5b, L9; L6 is CPU only) and for the indicator kinds tangent, pair, phase_advance and birkhoff (stretching and frequency are CPU only).

Spec: `workspaces/module-build/stages/01-spec/output/experiments-spec.md` (amendments D50 withdrawn, D51, D52, D53, D54, D55, D56, D57, D58, D59, D86, D87, D88, D94, D96, D125 to D131, D133, D138). Store layout: `schema/run-store.md` (version 2). Run block: preregistration Amendment A4, merged with the blocks of A5 and A6 in file order. Reports: `stages/04-verify/output/experiments-verification.md` (first and second scope), `experiments-d86-verification.md` (third scope), `experiments-d94-verification.md` (fourth scope), `experiments-d96-verification.md` (D96), `experiments-d125-verification.md` (sixth scope), `experiments-d138-verification.md` (D138). Oracle scripts: `verify/experiments.jl`, `verify/experiments-d94*.jl` and `experiments-d94-oracle.py` (O23), `verify/experiments-d125*.jl` and `experiments-d125-oracle.py`, `verify/experiments-d138.jl` (memory of a `clv` arm).

## Files

| File | Holds |
|------|-------|
| `Experiments.jl` | module, exports, include order |
| `inputs.jl` | `panel_inputs`: closed-form strings at BigFloat precision, validation before any computation |
| `prereg.jl` | `read_prereg`, `check_prereg`, `prereg_hash`: the SELF hash rule and the machine-readable panel block |
| `geometry.jl` | `grid_centres`, `torus_delta`, `torus_distance` |
| `screening.jl` | `screen_point!`, `screen_point`, `screen_buffer`, `screen_bytes`: allocation-free L5 screening with a compensated log sum |
| `predicates.jl` | `block_median`, `stuck_length`, `pred_T`, `pred_C`, `pred_S` |
| `periodic.jl` | residual, Newton step, `classify_trace`, `orbit_exponent`, `accept_residual` |
| `newton.jl` | one Newton solve with the D51 conditioning test: `error_bound`, `well_conditioned` |
| `orbits.jl` | orbit records, primitive period, canonical representative, deduplication and the separation refusal (E9, D52) |
| `search.jl` | `periodic_set`, `collect_orbits`: fixed points plus the Newton search per K and period |
| `draw.jl` | `cell_stream_seed`, `cell_rng`, `draw_candidates`, `place_X`, `place_R`, `place_R0`, `orbit_seed`, `y5_control` |
| `cells.jl` | screening of one K and the draws of its cells |
| `subsets.jl` | `select_subsets`: nested S_D and S_L with deterministic caps |
| `panel_tables.jl` | tables of the panel file: periodic orbits, controls, orbits, subsets, cells |
| `panel.jl` | `build_panel`: preregistration in, panel file and provenance sidecar out |
| `portrait.jl` | `portrait_content`: portrait data for the plotting script in `verify/` (plotting stays out of the package) |
| `parallel.jl` | work distribution written by item index, so output never depends on the task count |
| `provenance.jl` | `git_state`, `package_version` |
| `run_block.jl` | `run_block`, `read_run_block`, `block_text`, `block_hash`: the A4 `[run]` block, validated before any computation (D53a) |
| `run_grid.jl` | `record_grid`, `grid_hash`, `deviation_frame`, `code_version`; exact closed-form evaluation (decimals read as decimals) |
| `run_plan.jl` | `plan_run`, `plan_text`, `chunk_text`, `item_text`, `item_hash`: work items, chunks, hashes, step counts (R1, I11) |
| `run_backend.jl` | `resolve_run_backend`, `backend_table`, `cpu_only_method`, `launch_capacity`, `launch_groups` (R3, R4) |
| `run_device.jl` | `device_records`, `compute_group`: the isbits recorder on the KernelAbstractions kernels (CPU backend in tests, CUDA on the device), step-chunked launches, grid records in preallocated per-orbit arrays, fallback per group |
| `run_record.jl` | `OrbitRecord`, the non-raising residual monitor, the per-orbit recording loop on the shared tangent body, `hot_loop_bytes` (R2) |
| `run_store.jl` | `write_chunk` (atomic), `read_chunk`, `chunk_layout`, `read_json` (R6, R10) |
| `run_health.jl` | health checks of a chunk attempt: non-finite values, exceedance fraction, drift, setup check, exact-exponent controls (R5) |
| `run_campaign.jl` | `RunHooks`, session start checks (git tree, thread count), `exit_status` |
| `run_manifest.jl` | the `Session` state and the manifest (R7) |
| `run_resume.jl` | store scan, stale files, temporary files (R8), the lock of the store and the status rules of a session (D168) |
| `run_groups.jl` | launch-group loop, rerun on CPU, stop and pause rules (R3, R5) |
| `run_session.jl` | `run_campaign`, `default_store` |
| `run_pilot.jl` | `run_pilot`, `rerun_check` (R9, O12) |
| `run_cli.jl` | `cli`: argument parsing of `bin/chaoslab.jl` |
| `run_indicator.jl` | `[[run.indicator]]` and the arm key `indicators`: validation in two passes, `spec_text`, `spec_hash`, `ind_run_length` (R11, E27) |
| `run_indicator_chain.jl` | chains under the one-replacer rule, observables, reducer tuples, `orbit_bytes`, `group_capacity`, plan-time checks (E23 to E28, R13) |
| `run_indicator_record.jl` | the CPU recording loops of the six kinds, `IndBuf`, the result tables (E24, E25), frame checks (R14) |
| `run_indicator_device.jl` | the series and window kernels, `ind_device_records` (R16) |
| `run_indicator_store.jl` | `indicators/<id>/` datasets, provenance groups, pooled counts, root attributes (R15) |
| `run_indicator_health.jl` | finiteness table E31, `complete` and `failed` defects (R18) |
| `run_indicator_report.jl` | manifest table of the specs, flag counts, per-spec cost lines (R19) |
| `inputs_rounds.jl` | the D94 panel keys (R22): source, `screen_points`, `r_max`, `gate_rounds`, `quota`, `d_fraction`, `db_size`, `newton_grid_side`, `controls` |
| `rounds_streams.jl` | `random_screen_points`, `draw_pool_rounds`, `db_allocation`, `db_subset`: streams and draws of E32 to E38 |
| `rounds_panel.jl` | round cells, subset D, draw checks (R24), pool sidecar, manifest keys of the amendment |
| `round_log.jl` | `read_round_log`, `round_state`, `check_round_log`: the log is read, never written (R26, I37) |
| `run_rounds.jl` | plan with rounds: released rounds and arms (E39), cells `k<i>:<class>:r<round>` (E41), D_B, ref digest, store check of the ref chunks |
| `systems_inputs.jl` | panel input of the D125 scheme `systems` (R29): cells, classes, rules, controls; `integrator_method` (E45) |
| `systems_streams.jl` | `systems_points`, `systems_flow_starts`, `screen_floor`, `screen_ratio`, `class_bits`, `cell_quantile`, `systems_draw`, `systems_dsubset`, `control_exponents` (E46 to E54) |
| `systems_build.jl` | `systems_map` (maps and one-step flow maps from the exact texts), `integrator_text`, `integrator_step`, `seeded_frame`, `start_vector` (E44, E45, E55, E56) |
| `systems_panel.jl` | panel builder of the scheme `systems`: `screen_cell`, pools, draw, subset D, controls (R30 to R33) |
| `run_block_systems.jl` | run block tables `integrator` and `estimator`, arm keys `cells`, `vectors`, `frames`, `integrators`, `estimators`; `check_systems_plan` (R34, R35; on an arm with `orbits = "controls"` the `vectors` and `gali_k` checks use each control's d, D130, D131) |
| `run_plan_systems.jl` | items of the new kinds and their E55 text and chunk key (R35) |
| `run_systems_record.jl` | exponent items on d dimensions: orbit, seeded frame, diagnostics of E58, energy, `check_ofli_frame` (R36) |
| `run_systems_indicator.jl` | the tangent kind on the new systems: SALI, FLI, MEGNO, OFLI (flows), GALI (R37) |
| `run_systems_estimators.jl` | `cqr` (continuous QR at the E59 targets) and `clv` (pilot, transients, Ginelli window, angle summary) items (R38, R39, E59 to E62) |
| `run_pilot_systems.jl` | pilot starts and items of the new kinds (R43 item 2) |

## Determinism

Same inputs, same machine and Julia version: byte-identical panel file at any thread count (D52). The manifest records the Julia version and the StableRNGs version; host, time and thread data go only to the sidecar.

Runner: the stored datasets of a work item depend on its inputs and the code version only (I12): bit-identical for any thread count, launch capacity, chunk grouping and run order on the CPU. `auto` for Float64 follows the per-method record on the recording chain (D54: `[<device>."Float64".recorder.<method>]` in `data/gpu-benchmark.toml`, written by `verify/experiments-device.jl`); a missing entry, another thread count or `gpu_faster` false give the CPU. A device chunk records `backend` gpu and agrees with the CPU loop within backend_agreement (bit for bit on the KernelAbstractions CPU backend); a failed device chunk is rerun on the CPU. A resumed campaign equals an uninterrupted one in every dataset and attribute except times, host fields and session lists (I14). No random numbers are used by the runner; pilot starts come from a stream keyed by the pilot seed label.

## Indicators (D86) and rounds (D94)

Caller obligations of the Indicators layer (chains, pair, stretching, frequency, memory, backend), the limits that remain, and the rounds of D94: `runner-notes.md` in this folder.
