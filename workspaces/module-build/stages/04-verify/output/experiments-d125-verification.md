# Verification: experiments, Amendments D125, D126, D127, D128, D129, D130 and D131 (stage 04)

Status: seventh pass, accepted (owner decision below); next stage 05.

## Fourth pass (code a8c726b)

Fourth stage 04 pass. Code a8c726b is the fifth correction round: the third-pass review's R3-F1 to R3-F4 (MEDIUM) fixed, with Amendment D128 (end of `experiments-spec.md`: only a non-finite value or a health error marks a screening point failed, `systems[cell]["s"]` per mode, the `clv` failure counts `pilot`, `unstable set`, `run`; criteria D128a to D128c). The sections "Independent code review", "Owner decision at the checkpoint (2026-12-03)", "Independent code review, second pass", "Owner decision at the second checkpoint (2026-12-03)", "Independent code review, third pass" and "Owner decision at the third checkpoint (2026-12-03)" are kept verbatim from the earlier passes; the independent review of this pass is written by the orchestrator (`experiments-d125-review-4.md`). Everything above them is re-run on a8c726b: evidence, oracles, findings, audit. No owner decision is recorded for this pass.

Date: 2026-12-03, Julia 1.13.2, code at a8c726b. Spec: `experiments-spec.md`, "Amendment D125" (E44 to E62, R29 to R43, O28 to O35, D125a to D125x), "D126" (D126a to D126e), "D127" (D127a, D127b) and "D128" (D128a to D128c). Test plan and notes as in the second pass.

Verify scripts (all in `verify/`, environment `verify/`, each under 400 lines; wc: fix5 240, fix4 125, misc 202, calib 90):
- `experiments-d125-suite.jl`: the (S) test files, one verbose testset per file (`-t 4 --check-bounds=yes`). Changed: `ex_d125_fix5.jl` (the RED tests of the fifth round) added to the file list.
- `experiments-d125.jl` with `-common`, `-ind`, `-est`, `-fix`, `-fix4`, `-fix5`, `-misc`. Changed: `-fix5.jl` is new (section FIX5, below) and registered in `experiments-d125.jl`. The other section files are unchanged.
- `experiments-d125-calib.jl`, `-plot.py`, `-panel.jl`, `-oracle.py`: unchanged.

New section FIX5 (`experiments-d125-fix5.jl`, 240 lines; 65 lines in the log: 62 PASS, 0 FAIL, 3 INFO). Expected values come from the spec (R30 item 3 and D128 item 1, R41 item 1 text, E44, E45, E27, E62, R43 item 1, D128 items 2 and 3), the library (`Benettin` and `propagate_orbit`, `nominal_order`, `cqr_bytes` formula, `clv_bytes`, `FALLBACK_REASONS`, SHA-256 from `SHA`) and the stored files (chunk attributes `integrator`, `integrator_order`, `spec`, `spec_sha256`, `coordinate_mode`, `cell`, `backend_fallback_reason`, `failure_reasons`, the stored datasets), not from the runner's manifest or screening code.
- D128a, R3-F1: panel of one henon_heiles cell with a Leapfrog step of 2 and n_start = 40000 (39998 of 40000 screening points fail). The build is repeated at 1 task, 3 times at 4, 4 times at 8 and 3 times at 12 tasks: failed count and all class counts compared with the 1-task build. An independent serial screening with the library (Benettin over 40 and 10 map steps, non-finite or health error = failed) counts the failed points from the same starts. Then `_screen_points!` called directly at 1, 4 and 8 tasks: non-finite starts (NaN, Inf) mark exactly those points failed; a point of the wrong length and a point with a string coordinate propagate (not a health error).
- R3-F3: campaign with backend `auto` on new kinds (spectra, tangent spec, two cqr specs, a map cell in both modes, a lifted chain cell, the flow) and a campaign with backend `gpu` (plans and runs without a device here, resolved to the CPU): every `backend_table` row carries the sixth reason and the note, and every chunk attribute `backend_fallback_reason` is the sixth reason. A standard-map plan (`ex_fix(:small)`) has no row with the note.
- D128b: map cell `y3a` run wrapped and lifted, `ch2` and `hh1` lifted only: modes read from the chunk files' `coordinate_mode`, d from the stored starts, expected `s` by E44.
- R3-F4: `integrators` text against the chunk attribute `integrator`, order against `nominal_order` of the library method and the cqr chunk attribute `integrator_order`; `estimators` (cqr cq2 and cq4, clv cls and clr): kind, text equal to the chunk `spec`, SHA-256 of the text recomputed and compared with the manifest hash and `spec_sha256`, the sixth reason, `bytes_orbit` against M + R + S + B of E62 (M and R from the spec formulas or `clv_bytes`; c and n_g of the cqr series read from the stored datasets).
- D128c: a failing clv campaign (zero pilot gap, `gap_exclude` empty) and an ok campaign (the chaotic hh1 starts of `ex_d125_est.jl` D125o, summary and series angles): the three counts of every clv chunk entry against the counts derived from the chunk files' `failure_reasons` (pilot, unstable set, other), and no `clv` key on non-clv chunks.

Raw output: `experiments-d125-verify-log.txt` (suite, main script, calibration, panel build, oracle, sections separated by `########`). Figure: `experiments-d125-calibration.png`. Scratch artifacts are under the session scratchpad `d125-verify4/`; nothing under `data/` was written or touched.

Run times: suite 251 s (`-t 4`, concurrent with two FIX5 runs of the main script, so inflated); main script 191 s alone (`-t 12`; IND 46 s, EST 21 s, FIX 25 s, FIX4 24 s, FIX5 28 s, STORE 4 s, HASH 6 s; slower than the third pass, which measured 63 s, because the machine was busier and the compile of the new section is included); calibration D126d 455 s total (pairing 331 s, control 124 s) on 23 threads (wall 8 m 48 s with compilation); reduced panel build 13.1 s (20 threads, `EXV_SCR=20000`), rebuild with 4 tasks and chunk 256 19.7 s (script wall 38 s); Python oracle 0.5 s for the panel and both fixtures. Times are not comparable with the earlier passes.

## Fifth pass (code b251d4a)

Fifth stage 04 pass. Code b251d4a is the sixth correction round: the fourth-pass review's R4-F1 to R4-F6 (MEDIUM) fixed, with Amendment D129 (end of `experiments-spec.md`: exponent of a flow item as G(n) / (n tau h) in one division in T, chunk key of a new-kind item with `frame=`, `vectors=`, `integrator=`, screening errors naming cell and point, clv counts a function of the chunk file; criteria D129a to D129c). The sections above this one and below ("Evidence per criterion", "Oracles", "Findings", the earlier review and owner-decision sections) describe the earlier passes and are not rewritten; every earlier section of the verify scripts was re-run on b251d4a and stays PASS.

Verify scripts (all in `verify/`): `experiments-d125-fix6.jl` is new (section FIX6, 181 lines) and registered in `experiments-d125.jl` (header, `wants`, include, `section("FIX6")`); `ex_d125_fix6.jl` is added to FILES of `experiments-d125-suite.jl`. The other scripts are unchanged.

Section FIX6 (36 lines in the log: 30 PASS, 0 FAIL, 6 INFO). Expected values come from the spec, the library (`Chaoslab.propagate`, `propagate_cqr_series`, `exact`, `parse_precision`), the stored files and a 256-bit H written in the script; not from the runner's record or screening code.

| Item | Oracle | Result |
|------|--------|--------|
| R4-F1 | plan of arms with `cells = ["y3-a"]` and `["ch2", "y3-a"]` on a panel cell with a hyphen: L5 chunks hold only y3-a and 3 orbits (3 counted from my own panel list); L1 chunks hold both cells and 6 orbits (controls not selected); `y3-b` (unknown), `-y3a`, `Y3-a`, `y3 a` still refused naming `cells` | 7 PASS |
| R4-F2, D129c | `_screen_points!` with a point of the wrong length at point id 1, 5, 12, 16 of 16, cell ids `y3a` and `zz-7`, 1 and 4 tasks: root message names the cell (4 of 4 in each of the 4 settings) and contains the point id as a number (4 of 4); wrapper `DimensionMismatch` at 1 task and `CompositeException` at 4, root `DimensionMismatch`, not a `NumericalHealthError` | 4 PASS |
| R4-F3, D129c | zero-gap clv campaign (3 clv chunks: ordinal 1 fails at the pilot, 2 and 3 pending after the failure): uninterrupted manifest has 3 entries with exactly the keys pilot, unstable set, run; failed chunk (2, 0, 0), equal to the counts derived from its `failure_reasons`; pending entries (0, 0, 0). Killed after chunk 1: the manifest on disk holds the same (2, 0, 0), (0, 0, 0), (0, 0, 0); resumed run (manifest rebuilt): the same; counts after kill and resume equal the uninterrupted ones | 6 PASS |
| R4-F4, D129a | flow chunks on hh1, Leapfrog DKD step 0.05 (not a power of two), methods L1 (Benettin), L4 and L5 (QR), at Float64, Double64, BigFloat(256): stored exponent equals `Float64(G(n) / (n tau h))`, G the compensated total of the library run of the same orbit and frame in T, h = `exact(T, "0.05")`; 81 rows per precision (first, middle, last of 3 orbits x 9 columns), 0 differ at each of the three precisions; `@exponent_unit` = time, tau = 1. Non-vacuity: the old rule `Float64(lambda) / Float64(h)` differs from the D129 value in 11 of 81 rows at Float64 and in 42 of 81 at Double64 and at BigFloat(256). `cqr` items (cq2, 3 items, step 0.05, Float64): stored lambda<j> equals `Float64(l_j / (n tau h))` from the library series at every target, 0 of 276 differ | 5 PASS (campaign status, 3 precisions, cqr) |
| R4-F5 | hh1 panel build (n_start 200, 12 regular): every one of 12 flow starts has an `energy_defect` entry; equal bitwise to my 256-bit \|H(z) - E\| rounded once (12 of 12); largest 1.867e-17 against the bound 16 eps_53 max(1, E) = 3.553e-15; E47 section condition (q1 = 0, p1 > 0) 12 of 12 | 4 PASS, 1 INFO |
| R4-F6, D129b | plan with spectra, tangent indicators, cqr and clv (32 chunks: 23 map, 9 flow): every key ends with ` frame=<label> vectors=<k> integrator=<text>` with `integrator=-` on all 23 map chunks and the canonical text on all 9 flow chunks (0 differ); 32 keys pairwise different; no map key holds a flow text, no flow key holds `integrator=-`. Old kinds (I40): the 18 chunk keys of the standard-map plan equal the D53 form rebuilt from the item fields (0 differ), none holds `frame=`, `vectors=` or `integrator=`. The golden keys of p1, p2 and p3-abstention are asserted by `ex_d125_a.jl` (56 pass), not repeated | 4 PASS, 1 INFO |
| clv pilot | code reading, see "Findings" below | 1 INFO |

Totals of this pass (all raw output in `experiments-d125-verify-log.txt`, sections separated by `########`):
- Suite `experiments-d125-suite.jl` (`-t 4 --check-bounds=yes`): 3470 pass, 0 fail, 0 error (3345 of the fourth pass plus 125 of `ex_d125_fix6.jl`: F1 4, F2 6, F3 14, F4a 22, F4b 11, F5 8, F6 60). `ex_d125_a.jl` 56, grammar 33, panel 626, items 1574, est 123, store 63, fix3 95, fix4 38, fix5 54, fix6 125, d126_bounds 683.
- Main script (`-t 12`): 272 PASS, 0 FAIL, 29 INFO (fourth pass 242, 0, 23; the difference is FIX6, 30 PASS and 6 INFO). All earlier sections PASS.
- Calibration D126d (`-t 23`, 100 starts or frames per cell): 120 lines, 0 FAIL; figure `experiments-d125-calibration.png` regenerated from the new CSV.
- Panel build (`-t 20`, `EXV_SCR=20000`): reduced panel 11.8 s, rebuild with 4 tasks and chunk 256 20.0 s, byte-identical, PASS. Python oracle: panel 103 PASS, fixtures A and B 38 PASS each, 0 FAIL.
- Run times: suite 240 s (`-t 4`, concurrent with the main script and the calibration); main script 92 s alone (IND 20.6 s, EST 9.4 s, FIX 9.1 s, FIX4 10.2 s, FIX5 9.4 s, FIX6 13.3 s, STORE 1.2 s, HASH 2.3 s); calibration 5 m 43 s; panel build script 36 s; Python oracle 0.3 s plus 0.1 s per fixture. Times are not comparable with earlier passes. Scratch artifacts are under the session scratchpad `d125-verify5/`; nothing under `data/` was written or touched.

Findings of this pass:
- No code finding and no oracle disagreement. One verify-side error in the first FIX6 run, fixed in the script: the L1 orbit count of R4-F1 was taken as all panel orbits (8, controls included) while an arm selects only the non-control orbits of its cells (6).
- The first reconstruction of the clv pilot from the library (`propagate` with the item's frame) did not reproduce the stored `pilot_lambda` beyond the first digits, so no numeric pilot comparison is reported; the observation below is by code reading.
- clv pilot (not a FAIL, for the owner): `src/Experiments/run_systems_estimators.jl:102` still forms `Float64.(collect(reducer_final(red[1], fin[1]).lambda)) ./ h`, the per-step value rounded to binary64 and then divided by h. D129 item 1 states the one-division rule for the exponent columns of a flow item and says it holds "for every estimator and method on a flow"; the pilot spectrum is stored (`pilot_lambda`) and feeds the gap and unstable-set tests (E60), but it is not an exponent column, and for a step that is a power of two the two forms agree. Read literally the sentence could cover the pilot; the impl notes (item 4 of "Docs vs code") record that it was left untouched.
- Limits: the refusal of a flow start above 16 eps_53 max(1, E) (I49) is not exercised (the builder draws its own starts; the package test guard only); the golden keys of the three real studies are covered by the suite only.
- Doc versus code: D128 item 3 and `schema/run-store.md` speak of counts from "orbit failure texts" while the file stores `failure_reasons`; the key name `energy_defect` is in neither the spec nor the schema (found by the verify oracle by name, which is the implementation's); E55 says each component of `start=` is a decimal text while the run widens the binary64 start (`start_vector` now `T(parse(Float64, text))`, the two agree at Float64); the spec's E62 worked example lists 10 cqr columns while the stored orbit has 11 (V4, unchanged).

### Independent code review, fifth pass

Written by the orchestrator. Fresh Sonnet reviewer, spec and code only (no tests, notes, verify scripts or earlier reviews), code at b251d4a; full text in `experiments-d125-review-5.md`. Counts: CRITICAL 0, HIGH 1, MEDIUM 2, LOW 10.

| Id | Sev | Finding (short) | Spec |
|----|-----|-----------------|------|
| R5-F1 | HIGH | the clv path (`_md_clv_run`, `_clv_pilot`, `ClvGinelli(...; h = h)` in `run_systems_estimators.jl`) takes h as Float64, not the exact step rounded once to T; `pilot_lambda` is `Float64(G/n)/h` (two roundings); Double64 flow `lambda_fwd` off by about 3.5e-18 from the exact-h reference; `pilot_lambda` differs from the one-division form in 7 of 48 values (also Float64, h = 0.03, tau = 3) | D129 item 1, Compute ("h is passed as the exact step") |
| R5-F2 | MEDIUM | `check_systems_plan` on an arm with `orbits = "controls"` uses dmin = 4 and never compares an integer `vectors` with the control's own d: `vectors = 6` refused even when every control has d >= 6 | R37 |
| R5-F3 | MEDIUM | `prime_frames!` skips md items, so the OFLI frame check runs only at compute time inside a parallel region, not at campaign start (code reading, not reproduced; R4-F8 LOW raised) | R37 item 1 |
| R5-F4 to R5-F13 | LOW | y5 map built at 256 bits under `bigfloat_bits = 1024`; `drift_flag` flags NaN-blanked rows; launch capacity fixed 256-byte reducer; `_check_integrator` accepts `id`; `ambiguous` count nesting; clv `t = [0]` label; energy diagnostic quantized near 1e-17; `setup_check_steps` base keys on a systems panel; manifest text forms; R41 note replaced by K19 note in one case | see review |

R5-F1 is the clv pilot that the sixth stage 03 round left untouched (impl notes, Docs vs code item 4) and the FIX6 oracles reported by code reading only; the review extends it to the forward clv exponents through `ClvGinelli(h = Float64)`. Suspicion S1: L3 on the chain at tau = 3 fails the orthogonality health check (4.5e-11 against 1.9e-11, Float64), recorded as failures; the spec does not settle the threshold.

## Sixth pass (code 0b294c5)

Sixth stage 04 pass. Code 0b294c5 is the seventh correction round: the fifth-pass review's R5-F1 (HIGH), R5-F2 and R5-F3 (MEDIUM) fixed, with Amendment D130 (end of `experiments-spec.md`: clv pilot exponents G(n_p) / ((n_p tau) h_T) in one division in T, `ClvGinelli` given the exact step in T, an arm with `orbits = "controls"` checks an integer `vectors` against each control's d, the OFLI frame check of md items at campaign start; criteria D130a to D130d). The sections above and below this one describe the earlier passes and are not rewritten; every earlier section of the verify scripts was re-run on 0b294c5 and stays PASS.

Verify scripts (all in `verify/`): `experiments-d125-fix7.jl` is new (section FIX7, 171 lines) and registered in `experiments-d125.jl` (header, `wants`, include, `section("FIX7")`); `ex_d125_fix7.jl` is added to FILES of `experiments-d125-suite.jl`. The other scripts are unchanged.

Section FIX7 (55 PASS, 0 FAIL, 24 INFO). Fixture: hh1 with Leapfrog DKD steps 0.03 and 0.05 and the y3a map, tau 1 and 3, Float64 and Double64, three chaotic orbits each. Two clv estimators: `cl1` with 1800 pilot handoffs for tau 1 and `cl3` with 600 for tau 3 (with 300 the third hh1 orbit has no pilot gap at tau 1). Expected values come from the spec and the library (`propagate` with the L5 reducer, `ClvGinelli`, `exact`), not from the runner's record code.

| Item | Oracle | Result |
|------|--------|--------|
| D130a, R5-F1 | stored `pilot_lambda` against `Float64(G(n_p) / ((n_p tau) h))`, G from the library run, h = `exact(T, step)`, map h = 1; 12 configurations, 144 values | 0 of 144 differ. Non-vacuity: the two-rounding form differs in 36 of 96 flow values, 0 on the map |
| D130b, R5-F1 | stored `lambda_fwd` against the library covariant-vector run with `ClvGinelli` given the exact step in T and the stored transients | 0 of 144 differ (0 ulp, Double64 included). Non-vacuity: the binary64-step form differs in 14 Double64 flow values, 0 in Float64 |
| D130c, R5-F2 | controls arm: `vectors = "d"` accepted; all controls d = 6: 5 and 6 accepted, 7 refused; controls d = 4 and 6 with 5: refused as `arm[2].vectors: 5 exceeds d = 4 of the control (orbit 10)`; controls d = 2 and 4: 3 refused naming d = 2 and the orbit, 2 accepted; cell arms unchanged (5 on y3a refused "of a selected cell", 4 and "d" accepted); nothing written at plan time | 14 PASS |
| D130d, R5-F3 | OFLI frame parallel to the vector field at the start, orbit 8 at 1 and 4 threads, orbit 9 at 4 threads: direct `ArgumentError` naming spec `of`, member OFLI and the orbit, 0 chunk files (the map arm's chunk 1 precedes the OFLI chunks); a valid OFLI campaign (3 items) writes 3 files | PASS |

Totals of this pass (raw output in `experiments-d125-verify-log.txt`, same layout as the fifth pass):
- Suite (`-t 4 --check-bounds=yes`): 3508 pass, 0 fail, 12 files; `ex_d125_fix7.jl` 38, `ex_d125_fix6.jl` 20 of its own file run.
- Main script: 327 PASS, 0 FAIL, 53 INFO (fifth pass 272, 0, 29; the difference is FIX7). All 11 sections 0 FAIL.
- Calibration and panel logs 0 FAIL; figure not regenerated (calibration unchanged). Python oracle: 104 (103 PASS), 39 (38), 39 (38), 0 FAIL.
- Stage 03 full `Pkg.test` on 0b294c5: 1438151 pass, 0 fail, 3 broken (the 3 of the baseline).
- Nothing under `data/` was written or touched.

Findings of this pass: no code failure and no oracle disagreement.

### Independent code review, sixth pass

`experiments-d125-review-6.md` (fresh reviewer, spec and code only, code at 0b294c5): CRITICAL 0, HIGH 1, MEDIUM 3, LOW 3, nine suspicions. The reviewer confirmed D130 items 1 to 3 bitwise (Float64, Double64) and item 4 by reading.

| Id | Sev | Finding | Spec |
|----|-----|---------|------|
| R6-F1 | HIGH | `_clv_transients` builds the unstable set U from the pilot exponents in QR order, which at finite time need not be sorted, while `_md_clv_orbit` always passes the angle sets `1:\|U\|` and `(d+1-\|U\|):d`; when U is not a prefix (19 of 400 F3 starts at `unstable_fraction` 0.1 gave U = [1, 3]) the angles come from the wrong subspaces (min theta 0.0085 against 0.0014 on one orbit) | E60, E61 |
| R6-F2 | MEDIUM | screening forms G as `Float64(lambda) * n` and then divides by N h, not one division of the compensated total; 29 of 200 flow values differ by one ulp | E48, D129 item 1 |
| R6-F3 | MEDIUM | `gali_k` on an arm with `orbits = "controls"` still checked against a fixed d = 4 | R37, D130 item 3 by analogy |
| R6-F4 | MEDIUM | a `clv` estimator with orthonormalizer L6 in a Double64 arm passes the plan and throws inside the parallel region (LapackQR is Float64 only) | R37 plan-time refusal |

LOW R6-F5 to R6-F7 (clv `state` row labelled t = 0, warm-up key without d and integrator, manifest `fallback_reason` always the sixth reason) and suspicions S1 to S9 are in the review file. R6-F1 was checked against the code by the orchestrator (`run_systems_estimators.jl:93`, `:141`): U is a filter over indices, the angle sets assume a prefix.

## Seventh pass (code ead6ec1)

Seventh stage 04 pass. Code ead6ec1 is the eighth correction round: the sixth-pass review's R6-F1 (HIGH), R6-F2 to R6-F4 (MEDIUM) fixed, with Amendment D131 (end of `experiments-spec.md`: clv angles between the CLVs of exactly U and its mirror, ascending, prefix or not; the screening G is the compensated total rounded once, lambda = G / (N h) in one division, r from the totals; `gali_k` of a controls arm checked against each control's d; a `clv` estimator with L6 at a precision other than Float64 refused at plan time; criteria D131a to D131d). The only test change of the round is the helper `d125_ref_screen` in `ex_d125_ref.jl` (G from sum + comp, the change the test plan proposed). The sections above and below this one describe the earlier passes and are not rewritten.

Verify scripts (all in `verify/`): `experiments-d125-fix8.jl` is new (section FIX8) and registered in `experiments-d125.jl` (header, `wants`, include, `section("FIX8")`); `ex_d125_fix8.jl` is added to FILES of `experiments-d125-suite.jl`. The other scripts are unchanged.

Section FIX8 (38 PASS, 0 FAIL, 5 INFO). Expected values come from the spec and from independent computation (library CLVs with an own QR and SVD principal angle, 256-bit sums and divisions), not from the runner's record code.

| Item | Oracle | Result |
|------|--------|--------|
| D131a, R6-F1 | hh1, Leapfrog 0.05, tau 3, orbits 7 and 8 with U = {1, 3}, orbit 9 with U = {1}: stored `theta_min` (41 values) against the library angles for (U, mirror) and against an own QR + SVD principal angle between the CLVs of {1, 3} and {2, 4} | bitwise equal on 3 of 3 orbits; own angle max difference 6.1e-15. Non-vacuity: the prefix sets give min angle 0.6131 against 0.5895 (orbit 7) and 0.0934 against 0.0903 (orbit 8); orbit 9 unchanged. 15 PASS |
| D131b, R6-F2 | flow cell hh1 and map cell y3a, 120 starts, 1 and 4 tasks: G(N) and G(N/10) against the 256-bit compensated total rounded once; lambda and r against 256-bit divisions | 0 of 120 differ, max 0 ulp. Non-vacuity: the per-step form differs in 17 G, 14 lambda, 24 r of 120 on the flow, 11 r on the map. 10 PASS, 4 INFO |
| D131c, R6-F3 | controls arm `gali_k`: controls d = 6 with 5 and 6, d = 4 with 4, d = 2 and 4 with 2 accepted; d = 4 and 6 with 5 and d = 2 and 4 with 3 refused as `5 exceeds d = 4 of the control (orbit 10)` and the d = 2 analogue; cell arm keeps "of a selected cell"; nothing written | 8 PASS |
| D131d, R6-F4 | `clv` estimator with L6 in an arm with Float64 and Double64: `plan_run` and `run_campaign` throw `ArgumentError` naming `cl`, L6 and Double64, 0 chunk files; L6 at Float64 only and L5 at Double64 plan; method L6 at Double64 still refused | 5 PASS, 1 INFO (BigFloat on a clv estimator is refused earlier by the block grammar) |

Totals of this pass (raw output in `experiments-d125-verify-log.txt`):
- Suite (`-t 4 --check-bounds=yes`): 3556 pass, 0 fail; `ex_d125_fix8.jl` 48 (F1 19, F2 12, F3 9, F4 8).
- Main script: 365 PASS, 0 FAIL, 58 INFO (sixth pass 327, 0, 53; the difference is FIX8). FIX7 still all PASS.
- The calib, panel and Python oracle blocks of the log are carried over from the sixth pass (D131 does not touch them); the figure is not regenerated.
- Stage 03 full `Pkg.test` on ead6ec1: 1438199 pass, 0 fail, 3 broken (the 3 of the baseline).
- Nothing under `data/` was written or touched.

Findings of this pass: no code failure and no oracle disagreement.

### Independent code review, seventh pass

`experiments-d125-review-7.md` (fresh reviewer, spec and code only, code at ead6ec1): CRITICAL 0, HIGH 0, MEDIUM 1, LOW 5, six suspicions. The reviewer found D129 to D131 consistent with the spec by reading and smoke runs (Float64, Double64, BigFloat).

| Id | Sev | Finding | Spec |
|----|-----|---------|------|
| R7-F1 | MEDIUM | `_EXACT_TEXT` in `systems_streams.jl` accepts a rational with a decimal or exponent numerator (`0.5/3`, `1e2/3`); the plan passes and `exact_text` then throws a raw `ArgumentError: invalid BigInt` at run time, without the key | I41 |

LOW R7-F2 to R7-F6 (`control_exponents` chain_origin bare `DomainError` for K in (-4, 0); warm-up key without d and integrator; `_launch_capacity` reducer 256 bytes; `screen_cell` class counts include failed points; cell id `controls` not refused) and suspicions S1 to S6 are in the review file. R7-F1 was checked against the code by the orchestrator (`systems_streams.jl:18`, `:35`): the regex allows `(\.\d+)?([eE][+-]?\d+)?` before `/`, `exact_text` parses the numerator as `BigInt`.

## Evidence per criterion

(S) rows cite the fresh run: 3345 pass, 0 fail, 0 error (a_56, grammar 33, panel 626, items 1574, est 123, store 63, fix3 95, fix4 38, fix5 54, d126_bounds 683). `ex_d125_fix5.jl` (54) is new relative to the third pass; the other counts equal it.

| Criterion | Evidence | Result |
|-----------|----------|--------|
| D125a (S, [full]) | `ex_d125_a.jl` 56 pass: golden plans, chunk hashes, item texts, block hashes (42), real manifests (6), fixture goldens (3), rebuilt real panels (1); full package suite per the commit message of a8c726b (1437988 pass, 0 fail; not re-run here) | pass |
| D125b | `ex_d125_grammar.jl` 33 pass (valid inputs 20, malformed panel inputs, 0 files) | pass |
| D125c | `ex_d125_items.jl` testset "D125c systems": 17 pass | pass |
| D125d | `ex_d125_panel.jl` "screening points" 26, "starts of the flow cell" 12 | pass |
| D125e | "class predicates" 288, "Lambda_q" 35, "class bits ... 200 points per cell kind" 82. [full] counts: no frozen inputs; the reduced panel counts are below | pass (S) |
| D125f | "draw and subset D" 74, "built panel equals the reference draw" 44 | pass |
| D125g, D126b (tolerance form) | "controls" 14; D126b 433 | pass |
| D125h | "determinism ... forbidden content" 51; also process level here: reduced panel built with 20 tasks and with 4 tasks and chunk 256, panel and sidecar byte-identical | pass |
| D125i | grammar "valid blocks" 5, "malformed blocks" 4 | pass |
| D125j | items "D125j" 135 | pass |
| D125k | items "D125k" 325 (prefix, spread, Benettin gap, identical orbit, setup check, hot loop) | pass |
| D125l, D126c | items "D125l" 1032 (1000 spectra at d = 4, 6, 10, thresholds in the D126 form and, since D127a, with `1/h` at h = 1/20, flags, drift) | pass |
| D125m (S, V) | suite "D125m" 65; verify, 50 orbits per kind (froeschle, chain N = 2, henon_heiles; verify-only seeds EX_SEED + 68000): 700 (Y3), 700 (chain), 1000 (F3) column finals (SALI, FLI, fli1, SALI.L, MEGNO Y, Ybar, Ybar20, GALI G_2..G_4 and L, OFLI ofli, ofli1) equal the library reducers, 0 differences. G_2 of a GALI K = 2 item against SALI sqrt(1 - SALI^2 / 4) on 2500 rows of 150 orbits: max abs difference 4.4e-16 (bound 64 eps = 1.4e-14), relative 4.2e-14 where SALI >= 1e-3 | pass |
| D125m (V) = O33 | 20 regular starts of Y4 N = 2 (K = -1, eps = 0.3, amplitude 0.3), 20000 handoffs through the runner, slope of ln G_k on ln n over [1e3, 2e4]: median (G_2, G_3, G_4) = (-0.018, -1.98, -3.93); 18 of 20 within 0.4 of (0, -2, -4) with min G_2 >= 0.05 (90 percent; gali spec 70 percent, D108g 50 percent) | pass |
| D125n | est "D125n" 72 (library loop bitwise, targets, refusals, orbit equals L5, guard, sixth reason, cqr columns per unit time and running maximum). Verify oracle: CQR-R38 below | pass |
| D125o | est "D125o" 27 and 24 | pass |
| D125p | store "D125p" 16 | pass |
| D125q | store "D125q" 8; layout also read by O35 below | pass |
| D125r | store "D125r" 10 | pass |
| D125s | store "D125s" 13 | pass |
| D125t | store "D125t" 16 | pass |
| D125u | suite "layering and entry point" 4 pass. Source search of `src/Experiments` (55 files, 15 patterns for the draft's seed, sizes, horizons, energies, cell parameters, rule values, gate): 0 hits for 13; 2 listed hits judged by hand: `run_systems_record.jl:204` (the allocation probe `hot_loop_bytes` uses its own fixture parameter text "1/12", the same number as the draft's F3-E12 energy; not a study value, a probe fixture) and `run_indicator_record.jl:384`, `run_record.jl:318` (1e-8 pair separation of the older stretching and pair code, unrelated to the control gate). The stage 05 text of the D49 criterion 28 list was not checked (stage 05) | pass, with the listed hits |
| D125v | stage 05. Early look: `schema/run-store.md` has "Added by Amendment D125", `decision-log.md` has D125 and D126 rows, `src/Experiments/CONTEXT.md` names the scheme and `run_systems_estimators.jl`; the study's P1 closure not checked (draft, no amendment yet) | not verified (stage 05) |
| D125w | Reduced real panel from the draft's 12 cells (n_start 1024, scr_steps 20000, quota 8 per class, d_fraction 1/10, d_min 2, 3 controls; assumptions listed in the log): 179 orbits (176 drawn). O29 Python oracle: 0 differences in points, accepted starts (p1 bitwise), pairs consumed and rejected (F3-E8 1311 / 287, F3-E12 1568 / 544), draws, ids, in_D, cell and orbit seeds, start decimal texts, controls' exact exponents, pool counts, class-bit hash: 103 PASS, 0 FAIL. Fixtures A and B: 38 PASS each. The reduced panel has short and empty classes (for example y4-n3-s, y4-n4-w, y4-n5-w R empty; y3-b R 3 of 8; f3-e12 C 1 of 8) | pass |
| D125x | the preregistration is a draft with no machine-readable blocks: the real panel and plan cannot be built from a frozen input | not verifiable now |
| D126a | `ex_d126_bounds.jl` 202 pass; and D126d below | pass |
| D126b | 433 pass; and D126d below | pass |
| D126c | covered by "D125l" (1032) | pass |
| D126d (V) | Study cells at full size (12 cells of the draft, plus controls y5 d = 4 and 10, chain origin N = 3 with K = 1.5 and K = 0), 100 verify-only starts or frames each (seeds EX_SEED + 67000 + j), N = 2^10, 2^12, ..., 2^20, method L5 (controls also L1). Pairing: worst C_pair (|lambda_i + lambda_(d+1-i)| N) over the 12 cells 8.70 (Y4-N3-s, N = 1024), 6.27 at Y3-a, N_1; worst ratio to the bound 0.235; default 37 gives 4.3 times margin. Controls: worst C_ctl 6.58 (y5 d = 10) for the hyperbolic ones, N-independent; the zero exponent (K = 0) grows exactly 1.00 per ln N and reaches 13.86 at N_1, ratio 0.247; default 56, margin 4.0. No bound exceeded (0 FAIL lines). Plot: `experiments-d125-calibration.png`. Re-run on a8c726b with 100 starts: the 120 D126d lines (pairing and controls) are identical to the third pass line for line (diff of the result lines empty), so D127 and D128 change no D126d number: the calibration measures the pairing constant and the control constant, which D127 does not touch (maps and exact-exponent controls have h = 1, and the flow cells F3 enter only through the `C_pair` term) | pass |
| D127a (S) | `ex_d125_fix4.jl` "D127a" 10 pass (d = 4, 6 at h = 1/20, 1/40; a map item; d = 2) | pass (S) |
| D127a (V) | Stored thresholds of 96 flow items (48 starts at h = 1/20 and at h = 1/40, N = 1048570), 12 map items, the d = 4 control: stored `pair` threshold equals `C / (t_1 h) + S` from the stored `sum` threshold in every item (0 off at rtol 1e-12; h = 1 for maps and the control, so those are unchanged). `Q = G_max / tau + M_max` recovered by `S h / (d 16 eps)`: flows 5.00 to 5.005 (h = 1/20) and 5.000 to 5.001 (h = 1/40), maps 13.92 (y3a) and 20.42 (ch2), control 17.19; all above 1, and the medians at the two steps agree (ratio 1.00); a threshold without the factor `1/h` would give Q h = 0.25 and 0.125. K24 table below. d = 2 and maps unchanged: see R2-F4 and the map rows of the table | pass |
| D127b (S) | `ex_d125_fix4.jl` "D125F1 and D127b" 3 pass | pass (S) |
| D127b (V) | OFLI alone, OFLI in a chain and GALI alone on a standard-map arm: `plan_run` raises `ArgumentError` "OFLI (GALI) is defined on the new system kinds only (arm `a` is of the existing k...)" naming the spec `tg` and the member, 3 of 3; `run_campaign` refuses before any computation, 0 files in the store and manifest, 3 of 3. OFLI on an hh1 arm and GALI on y3a and hh1 arms plan (3 and 6 items). An OFLI spec on a Froeschle arm is refused too, as the flow-cell rule of R34 item 3 says (my first verify arm planned it on y3a; the oracle was corrected, not the code) | pass |
| D128a (S) | `ex_d125_fix5.jl` "D125F5 F1" 7 and "F2" 6 pass | pass (S) |
| D128a (V) | Panel of one henon_heiles cell, Leapfrog step 2, n_start = 40000, 40 screening steps: 39998 of 40000 points fail at 1 task. Failed count 39998 at 1 task, 3 repeated builds at 4, 4 at 8 and 3 at 12 tasks (10 builds), every class count (failed, no_ratio, regular, chaotic, weak, strong, ambiguous) equal to the 1-task build in 10 of 10. Independent serial screening with the library (Benettin G(40) and G(10), non-finite or health error): 39998 failed, equal. Direct `_screen_points!` at 1, 4, 8 tasks: non-finite starts at points 2 and 4 of 6 give failed = [2, 4], the other four points keep finite G and G_back, equal to the 1-task values bitwise; a point of the wrong length (DimensionMismatch) and a point with a string coordinate (MethodError) propagate in 6 of 6 calls | pass |
| D128b (S) | `ex_d125_fix5.jl` "D125F5 F4a" 3 pass | pass (S) |
| D128b (V) | Plan with `y3a` run wrapped and lifted, `ch2` lifted, `hh1` lifted (modes read from the 5 map and flow chunk files): manifest `systems` `s` = {lifted: 4, wrapped: 8} for y3a, {lifted: 4} for ch2 and hh1, equal to E44 (wrapped 2 d, lifted d, d = 4) | pass |
| D128c (S) | `ex_d125_fix5.jl` "D125F5 F4d" 4 pass | pass (S) |
| D128c (V) | Failing clv campaign (zero pilot gap, `gap_exclude` empty): 1 clv chunk entry, manifest {pilot 2, unstable set 0, run 0}, derived from the chunk file's 2 failure reasons {2, 0, 0}, equal; ok campaign (chaotic starts, summary and series angles): 2 clv chunk entries, manifest {0, 0, 0}, 0 failure reasons in the files, equal; no `clv` key on a non-clv chunk entry in either campaign. The bucket `unstable set` is not reached by the verify campaigns (d = 4 hh1 spectra cannot produce an unstable set larger than d / 2 or an empty one with `unstable_fraction` in (0, 1]); only the counting rule is tested through `pilot` and the zeros, see the limit in Findings (V5) | pass, with the limit |
| R3-F1 | see D128a (V): thread-count independence of the failed count | pass |
| R3-F2 | see D128a (V): propagation of non-health exceptions, failed marking of non-finite points | pass |
| R3-F3 (S) | `ex_d125_fix5.jl` "D125F5 F3" 15 pass | pass (S) |
| R3-F3 (V) | Campaign with backend `auto` (4 backend_table rows: L5, cq2, cq4, tg) and with backend `gpu` (4 rows): each row backend cpu, request auto or gpu, reason "reducer is CPU-only" (`FALLBACK_REASONS[6]`), note "no device recorder path for the system kind"; chunk attribute `backend_fallback_reason` equal to the sixth reason in 11 of 11 (auto) and 5 of 5 (gpu) chunks; standard-map plan: 0 rows with the note (the rows keep their keys) | pass |
| R3-F4 (S) | `ex_d125_fix5.jl` "D125F5 F4b" 4, "F4c" 15 pass | pass (S) |
| R3-F4 (V) | `integrators`: `lf` text "Leapfrog,DKD,0.0625" equals the chunk attribute `integrator` of 5 chunks, order 2 equals `nominal_order` of the library method and the cqr chunk `integrator_order`; `kl` (no chunk uses it) text "KahanLi,8,0.125", order 8. `estimators`: cq2, cq4 (cqr) and cls, clr (clv): text equals the chunk `spec`, SHA-256 recomputed from the text equals the manifest hash and `spec_sha256` (4 of 4), fallback reason the sixth reason (4 of 4), `bytes_orbit` equals E62: cq2 2984 (M 240, working 720, series c = 11 columns x n_g = 23) and cq4 1872 (144, 432, c = 9, n_g = 18), cls 11536 and clr 11864 (M 240, `clv_bytes` 11296, series c = 0 or 1, n_g = 41) | pass |
| R2-F2 | 100 hh1 starts at N = 160 and 100 at N = 400: stored final `ofli` and `ofli1` equal `ofli_total(final, ofli_initial)` of the library bitwise, 200 of 200 (largest difference 0). The s = 0 term changes the value in 2 of 100 (`ofli`) and 7 of 100 (`ofli1`) starts at N = 160 and in 0 and 2 of 100 at N = 400, so 9 starts separate the two rules; the review's 543 of 1000 came from other starts (not reproduced here); the (S) fixture `D125F2` uses three starts chosen to separate the rules (8 pass). The D125m oracle, now written with `ofli_total`, also has 0 differences (100 orbits) | pass |
| R2-F4 | d = 2 y5 control (mu = 3, N = 2000): `sum` and `pair` thresholds 3.79e-14 each, equal, S / (16 eps) = 10.7 (a base-rule value of about 1e-14; the old rule gave 0.185). (S) `D125F4` 4 pass | pass |
| R2-F8 | `@step_time` of the 96 flow items is the string "1/20" or "1/40", equal to the integrator text, 96 of 96. (S) `D125F8` 7 pass | pass |
| R2-F5, R2-F6, R2-F7 | (S) only: `D125F5` 2, `D125F6` 2, `D125F7` 2 pass; no verify oracle | pass (S) |
| D126e | `ex_d126_bounds.jl` "D126e" 48 pass | pass |

### K24 ratio table (D127a)

Realized final running maximum of the diagnostic over the stored threshold (verify-only starts, seeds EX_SEED + 68000 + 31, hh1 class "st", method L5, k = d). "old" is the threshold without the factor 1/h in the rounding term (the code of b9e54d7: `S_new h` for `sum`, `C / (t_1 h) + S_new h` for `pair`).

| Group | Orbits | N (handoffs) | max sum / threshold (new) | max sum / threshold (old) | max pair / threshold (new) | max pair / threshold (old) | Result |
|-------|--------|--------------|---------------------------|---------------------------|----------------------------|----------------------------|--------|
| flow, h = 1/20 | 48 | 1048570 | 0.0152 | 0.304 | 5.84e-4 | 5.84e-4 | pass |
| flow, h = 1/40 | 48 | 1048570 | 0.01705 | 0.6822 | 2.98e-4 | 2.98e-4 | pass |
| map y3a | 6 | 174760 | 3.65e-3 | 3.65e-3 | 0.01499 | 0.01499 | pass |
| map ch2 | 6 | 174760 | 3.06e-3 | 3.06e-3 | 0.01308 | 0.01308 | pass |
| control d = 4 (y5, mu 3 and 5/2) | 1 | 174760 | 6.82e-3 | 6.82e-3 | 6.13e-4 | 6.13e-4 | pass |

The new `sum` ratios equal the old ones times h (0.304 / 20 = 0.0152, 0.6822 / 40 = 0.01705), the amendment's mechanism; the review's old values 0.16 to 0.65 at 6 to 24 orbits agree with 0.30 and 0.68 at 48 orbits. The `pair` ratio does not change at these N because `C / (t_1 h)` dominates the threshold. Only 48 starts per step and one d = 4 control instance: the K24 text asks for at least 200 starts per cell kind for a calibration of a bound, which is not repeated here (the bound is a mechanism, not an observed maximum); maps are unchanged by construction (h = 1).


## Oracles

| Oracle | Evidence | Result |
|--------|----------|--------|
| O28 | `ex_d125_a.jl` 56 pass, golden records unchanged | pass |
| O29 | D125w above | pass |
| O29a | D125f "draw and subset D" (hand tables) 74 pass | pass |
| O30 | Platform `sha256sum` (stdin): 63 stream texts equal the module's seeds (0 differ); 63 of 63 item texts of a plan holding spectra, cqr, clv and indicator items give the plan's item hash (0 differ); 27 spectrum items rebuilt by the test helper from the E55 lines hash equal | pass |
| O31 | analytic spectra at 1024 bits: suite D125g, D126b, D125s (pass); pairing and sum at rounding level in D125l | pass (S) |
| O32 | independent BigFloat(256) QR, ForwardDiff: not run | not verified |
| O33 | see D125m (V) | pass |
| O34 | Angle summary and histogram from the stored `theta_min` series: 0 differences in 51 values; `lambda_fwd` equal (3 of 3). cqr series (6 items): `lambda<j> = l_j / (n h)` at every target bitwise (6 of 6), last row equals the library's final `lambda` and `Emax` (6 of 6), `orth` equals the running maximum of the per-Q-step defect (6 of 6) and is non-decreasing. Stored cqr `lambda_1` minus stored L5 `lambda_1`: max 0.0199 (gate 0.1, unit sanity only). Unchanged from the second pass | pass |
| O35 | 32 chunk files read by HDF5.jl: 163 root attribute, 18 cqr, 6 clv-no-energy, 32 clv, 54 orbit attribute, 210 dataset checks, 0 violations; `h5dump -H`: 552 datasets equal HDF5.jl's 552. The flow chunks' `step_time` is now text (R2-F8 above); the checker accepts it | pass |
| H1 (second pass) | 33 of 33 non-linear items equal the library `lambda / h` bitwise; tau = 2 and 4 against tau = 1: 1.3e-15 and 4.0e-14; 12 control items in tolerance | pass |
| H2 (second pass) | 8 of 8 chunks one `vectors` value; 12 (orbit, vectors) pairs for 6 orbits, last rows bitwise equal to the library | pass |
| H3 (second pass) | existing-kind manifest `defaults` key set equals the real p1, p2, p3 manifests (3 of 3); the new-kind manifest holds 37 and 56 | pass |
| H5 (second pass) | 10 backend-table rows: cpu 10 of 10 empty reason; gpu and auto 10 of 10 cpu with `FALLBACK_REASONS[6]` | pass |
| H4 (second pass) | (S) only: `ex_d125_fix3.jl` H4 | pass (S) |
| D127a, D127b, R2-F2, R2-F4, R2-F8 (third pass) | section FIX4, rows above; K24 table above; re-run on a8c726b with the same numbers (flow h = 1/20 sum 0.0152 of the threshold, h = 1/40 0.01705; map and control rows unchanged) | pass |
| D128a to D128c, R3-F1 to R3-F4 (fourth pass) | section FIX5, rows above (all PASS); first run of the oracle found two verify-side errors, see V4 | pass |

## Findings of the verification

- No code finding in this pass and no oracle disagreement with the code. Main script: 242 PASS, 0 FAIL, 23 INFO; suite 3345 pass, 0 fail; calibration 120 lines, 0 FAIL; panel oracle 103 PASS (panel), 38 PASS (fixtures A and B), 0 FAIL.
- V4 (verify side, fixed in the script). Two errors of the first FIX5 runs were mine, not the code's: (a) the bytes(orbit) oracle for `cqr` counted only the float columns of the stored orbit (10 and 8) and so found 2800 and 1728 against the runner's 2984 and 1872; the stored time axis `t` is an integer dataset, c = 1 + d + k + 1 + 1 = 11 and 9 (t, state, the k + 1 series columns and the energy) reproduces the runner's values to the byte; the spec's worked example (b) lists 10 columns, which omits the energy column and is given as "about 15.5 kB" (approximate by its own words); (b) a third clv campaign with `unstable_fraction` = 3.0 was refused by the run block ("must be inside (0, 1]"), so it was dropped.
- V5 (limit of the D128c oracle). Only the buckets `pilot` (2 failing orbit reasons) and the all-zero case are exercised by a real campaign. A real `unstable set` or `run` failure needs a spectrum outside the d = 4 Henon-Heiles pilot or a numerical failure during the run; the classification of such a reason (the strings "pilot" and "unstable set" in the stored `failure_reasons`, everything else `run`) is the oracle's reading and is shared with the runner's rule only through the (S) test "D125F5 F4d", which also covers the zero gap. Not tested: a chunk with several kinds at once.
- V6 (reading of E62). The spec does not fix the cqr series columns or the clv transient length to the digit; the oracle takes c from the stored datasets and `n_b` = `transient_cap` for clv (the reading the package test D125o also uses). Agreement to the byte under those readings.
- V7 (limit of D128a). The independent serial count agrees with the builder because the failing points fail by non-finite values of the step-2 Leapfrog run under any unit deviation; the oracle's deviation seed is its own. A cell where failure depends on the deviation (health error of the stream only for some frames) would need the runner's seed; not tested. The failed-by-health-error path itself (a `NumericalHealthError` marking a point failed) is exercised only through the 39998 failures of the Leapfrog cell, whose split between non-finite and health error is not recorded.
- V1 to V3 (third pass) stand: V1 (D125m OFLI oracle now with `ofli_total`, fixed); V2 (G_max and M_max of the runner not re-derived; Q >= 1 bound only); V3 (the review's 543 of 1000 starts with the s = 0 term winning not reproduced; 9 of 200 here).
- F2 to F9 of the first pass stand as written there (F2 manifest lacks the flow window keys; F3 R40 wording; F4 "SALI-derived L" for K = 2; F5 package test D125m does not compare some columns, the verify script does; F6 per-orbit seed rule inferred from D94; F7 study consequence, short and empty classes on the reduced panel, seen again in this run; F8 draft control gate 1e-8 below the D126 tolerance at N_1; F9 test constants use eps = 2^-52). F10 (a line of `ex_d125_items.jl` asserting `/ (it.tau * h)`) and F11 (no helper for the linear y5 control) were not re-examined; F11 still holds.

## Audit

| Check | Pass condition | Result |
|-------|----------------|--------|
| Evidence | Every acceptance criterion has a number or a plot | pass, except D125v (stage 05), D125x (not verifiable: draft preregistration) and O32 (not run) |
| Review closed | No open CRITICAL or HIGH review finding | pass: the sixth review's R6-F1 (HIGH) and R6-F2 to R6-F4 are closed in ead6ec1, each with a passing (S) test (`ex_d125_fix8.jl`, 48) and a FIX8 verify oracle (38 PASS); the seventh review (`experiments-d125-review-7.md`) has no CRITICAL or HIGH: 1 MEDIUM (R7-F1), 5 LOW |

## Not verified

- D125x: needs the frozen preregistration with machine-readable blocks (the draft has none).
- D125v: stage 05 (documents); only the early existence check in the log. The text of `schema/run-store.md` for D128 (the `s` table, the `clv` counts, the backend note) was not read in this pass.
- O32: the BigFloat(256) QR or Benettin comparison at 50 starts per cell kind and the ForwardDiff or complex-step check of the analytic tangents were not run.
- D125e [full] counts and D125a [full] at the study's frozen inputs: no frozen inputs; reduced panel counts only. The full `Pkg.test` was not re-run in this pass (commit message figure 1437988 only).
- D127a at the study's horizon and cell count: 48 starts per step at N = 1048570, not the 200 starts per cell kind of the K24 text; G_max and M_max not re-derived (V2); only the steps 1/20 and 1/40 were run.
- D128c: real `unstable set` and `run` failure kinds (V5). D128a: the health-error path of `_screen_points!` separately from non-finite values (V7); a GPU backend with a real device (the machine has none; `gpu` resolved to the CPU as the rule says).
- R2-F5, R2-F6, R2-F7: (S) tests only. LOW findings and suspicions of the second and third reviews (R3-F5 to R3-F16) are not re-examined.

## Independent code review

Fresh Sonnet subagent, given the spec and the code (`git diff 6211662 937fb30 -- src/ _config/numerics-defaults.toml`), not the notes or the tests. Full text: `experiments-d125-review.md` (1 CRITICAL, 5 HIGH, 10 MEDIUM, 14 LOW, 5 suspicions). Open at this checkpoint:

| Id | Severity | Where | Finding | Checked by the orchestrator |
|----|----------|-------|---------|-----------------------------|
| C1 | CRITICAL | `run_systems_estimators.jl` 25 | the `cqr` series column `lambda<j>` stores the library's integrated growth `l`, not the exponent `l / t` (same as F1 above; the test est 36 and `schema/run-store.md` encode `l`) | yes: `continuous_qr.jl` 139 returns `l` and `lambda = l / t`; F1 measures the factor t on 6 of 6 items |
| H1 | HIGH | `run_systems_record.jl` 94, 183; `run_systems_estimators.jl` 82 | exponents divided by `tau h`, but `reducer_final.lambda` is already per map step (`Tangent._orbit_body` counts `n += tau`): wrong by the factor tau for tau > 1; every test uses tau = 1 | yes: `_md_loop!` uses `Tangent._orbit_body` (`orbit.jl` 53 `n += tau`), QR `lambda = total / n` |
| H2 | HIGH | `run_plan.jl` 213 to 216 | the chunk key has no `vectors`: two arms differing only in `vectors` share a chunk and an orbit group; the store write fails on the duplicate | no |
| H3 | HIGH | `run_manifest.jl` 71 | the manifest writes the whole `plan.defaults`, so the new `pairing_const` and `control_const` enter the manifests of p1, p2 and p3 (I40, R43 item 1); the golden records do not cover the manifest `defaults` table | partly: line 71 writes `plan.defaults`; the golden capture (`ex_d125_golden_fn.jl`) holds no `defaults` |
| H4 | HIGH | `run_systems_estimators.jl` 13, 41 | the `cqr` item records every Q-step into a Dict (`every = 1`): hundreds of MB per orbit at 2^20 against the E62 charge of about 15 kB | no |
| H5 | HIGH | `run_backend.jl` 7, 54 | a tangent spec item on a new system kind is not CPU-only; `gpu` routes it to the d = 2 device kernels (R41 requires the CPU with the sixth reason) | no |

The MEDIUM and LOW findings (M6 is the running-maximum half of F1) stay in the review file for the decision on the return path.

## Independent code review, second pass

Fresh Sonnet subagent, given the spec and the code (`git diff 6211662 b9e54d7 -- src/ _config/numerics-defaults.toml` and the library functions called), not the notes, the tests or the first-pass review. Full text: `experiments-d125-review-2.md` (0 CRITICAL, 1 HIGH, 7 MEDIUM, 18 LOW, 9 suspicions; its ids F1 to F26 are written R2-F1 to R2-F26 here). It raised nothing on the first-pass C1 and H1 to H5.

| Id | Severity | Where | Finding | Checked by the orchestrator |
|----|----------|-------|---------|-----------------------------|
| R2-F1 | HIGH | `run_block_systems.jl` 168 to 177, 235 to 237; `run_plan.jl` 367; `run_indicator_chain.jl` 27 | `OFLI` or `GALI` as a member of a tangent spec on an arm of the existing kinds (standard map) is accepted: the refusal is only in `check_systems_plan`, which `plan_run` calls only when a new-kind base or arm exists; `_ind_member` then falls through to `RLI`, so RLI values are stored under the `OFLI` columns without an error | yes: `plan_run` gates `check_systems_plan` on `any(is_md_base, bases) \|\| any(newkind_arm, arms)`; `_ind_member` has no `OFLI` or `GALI` branch and returns `RLI` |
| R2-F2 | MEDIUM | `run_systems_indicator.jl` 15 to 19 | stored `ofli`, `ofli1` omit the s = 0 term (differ from `ofli_total` on 543 of 1000 Henon-Heiles cases) | no |
| R2-F3 | MEDIUM | `run_systems_record.jl` 18, 21 | the `sum` threshold (and the rounding term of `pair`) is not scaled by 1/h while the series are per unit time; worst ratio 1.05 at h = 1/64, 2.4 at h = 1/256, 0.16 to 0.65 at the study steps 1/20 and 1/40 | no |
| R2-F4 | MEDIUM | `run_systems_record.jl` 15 to 22 | no d = 2 branch in `diagnostic_thresholds`: a y5 control with d = 2 gets `pair` 0.185 instead of about 1.2e-14 (D126c) | no |
| R2-F5 | MEDIUM | `run_block.jl` 185 to 186; `run_block_systems.jl` 9 | class ids with uppercase letters other than R, T, C, S, X are valid in the panel but refused by the health setup check | no |
| R2-F6 | MEDIUM | `run_pilot_systems.jl` 55 to 59; `run_campaign.jl` 66 | `[run.pilot].clv_window` enters only the item hash; the pilot runs the study window | no |
| R2-F7 | MEDIUM | `run_plan_systems.jl` 48 | a flow arm without `coordinate_mode` inherits `wrapped`; accepted at plan time, `ArgumentError` at run time | no |
| R2-F8 | MEDIUM | `run_systems_record.jl` 226 | root attribute `step_time` written as binary64; schema and E57 say the exact text | no |

The LOW findings and suspicions stay in the review file for the decision on the return path.

## Independent code review, third pass

Fresh Sonnet subagent, given the spec (D125, D126, D127) and the code (`git diff 6211662 5e7144f -- src/ _config/numerics-defaults.toml`), not the notes, the tests or the earlier reviews. Full text: `experiments-d125-review-3.md` (0 CRITICAL, 0 HIGH, 4 MEDIUM, 12 LOW; its ids are written R3-F1 to R3-F16 here). I40 by code reading only.

| Id | Severity | Where | Finding | Checked by the orchestrator |
|----|----------|-------|---------|-----------------------------|
| R3-F1 | MEDIUM | `systems_panel.jl` 40, written at 24 | the screening `failed` flags are a `BitVector` written from parallel tasks; bits share 64-bit words, so concurrent writes can lose flags and the failed counts can depend on the thread count (I42); only when a screening point fails | yes: `failed = falses(M)` and `failed[j] = true` inside the `_par` task body |
| R3-F2 | MEDIUM | `systems_panel.jl` 22 | blanket `catch` turns programming errors into failed screening points without a message | no |
| R3-F3 | MEDIUM | `run_backend.jl` 7 | the R41 note "no device recorder path for the system kind" is never recorded with the sixth fallback reason | no |
| R3-F4 | MEDIUM | `run_systems_record.jl` 238 to 251 | the manifest lacks parts of the R43 content (integrator canonical text and order; estimator hash, text, bytes; `s`; clv failure counts) | no |

The LOW findings and suspicions stay in the review file.

## Independent code review, fourth pass

Written by the orchestrator (`experiments-d125-review-4.md`).

Fresh Sonnet reviewer, spec and code only (no tests, notes or earlier reviews), code at a8c726b; full text in `experiments-d125-review-4.md`. Counts: CRITICAL 0, HIGH 0, MEDIUM 6, LOW 7.

| Id | Sev | Finding (short) | Spec |
|----|-----|-----------------|------|
| R4-F1 | MEDIUM | arm key `cells` (and `frames`) refuses a hyphen that the panel accepts in cell ids: a valid panel cell like `y3-a` cannot be named by an arm | R29 item 1, R34 item 2 |
| R4-F2 | MEDIUM | a non-health screening exception is rethrown raw, without the cell and point that D128 item 1 requires; with several tasks it arrives as a `CompositeException` with no message | D128 item 1 |
| R4-F3 | MEDIUM | clv failure counts come from `o.failure`, which is not stored in the chunk file: a resumed campaign rebuilds a failed chunk entry with 0/0/0; a pending entry has no counts (orchestrator confirmed `run_store.jl:208` reads failure as `""`) | D128 item 3, D128c, R8 |
| R4-F4 | MEDIUM | QR and Benettin flow exponents are rounded to Float64 and divided by `Float64(h)` (two roundings), not divided once by exact h in T as E57 says and as `cqr` does; 1 ulp differences for BigFloat | E57, I50 |
| R4-F5 | MEDIUM | the start energy defect of flow starts is neither recorded nor asserted against `16 eps_53 max(1, E)` (measured 2e-17, inside) | E47, I49 |
| R4-F6 | MEDIUM | map chunk keys lack `integrator=-` and carry an unspecified `vectors=<k>` (orchestrator confirmed `run_plan.jl:216`) | R35 item 2, R40 |
| R4-F7 to R4-F13 | LOW | flow plan text has no time; OFLI frame check at run time, not before the first chunk; clv histogram edge rounding; screen `G(n)` rebuilt from lambda, count nesting; md launch capacity uses the base reducer constant; estimator `fallback_reason` also on `cpu` requests and `bytes_orbit` of the first item only; frame label grammar vs E56 | see review |

R4-F5 is review-3 F10 (LOW then) raised to MEDIUM. R4-F2 and R4-F3 are gaps in the round-5 fixes against D128. The verification oracles (FIX5) did not exercise resume or the error message, so they do not contradict R4-F2 and R4-F3.

## Owner decision at the checkpoint (2026-12-03)

Not accepted. C1 / F1: "Αλλάζει ο κώδικας": the spec stands (R38 item 1: exponents per unit time, `orth` a running maximum); the runner, the test est 36 and `schema/run-store.md` follow it. Return path: stage 02 (third D125 correction round: RED tests for C1, H1 to H5) with an owner checkpoint, then stage 03, then stage 04 again.

## Owner decision at the second checkpoint (2026-12-03)

Not accepted. Review closed fails on R2-F1. Owner: "Στο 02: F1 και MEDIUM". Return path: stage 02 (fourth D125 correction round: RED tests for R2-F1 and the MEDIUM findings R2-F2 to R2-F8) with an owner checkpoint, then stage 03, then stage 04 again. The LOW findings and suspicions are not in this round.

## Owner decision at the third checkpoint (2026-12-03)

Not accepted. The audit passes, but the owner returns the four MEDIUM findings of the third review. Owner: "Στο 02: MEDIUM". Return path: stage 02 (fifth D125 correction round: RED tests for R3-F1 to R3-F4) with an owner checkpoint, then stage 03, then stage 04 again. The LOW findings and suspicions are not in this round.

## Owner decision at the fourth checkpoint (2026-12-03)

Owner: "τα MEDIUM πίσω στο 02". Stage 04 is not accepted. The six MEDIUM findings of the fourth review (R4-F1 to R4-F6) go back to stage 02 for a sixth correction round (RED tests, then stage 03). The seven LOW findings (R4-F7 to R4-F13) stay open and out of scope.

## Owner decision at the fifth checkpoint (2026-12-04)

Owner: "Στο 02: F1 και MEDIUM". Stage 04 is not accepted. Review closed fails on R5-F1 (HIGH). R5-F1, R5-F2 and R5-F3 go back to stage 02 for a seventh correction round (RED tests, then stage 03). The ten LOW findings (R5-F4 to R5-F13) and suspicion S1 stay open and out of scope.

## Owner decision at the sixth checkpoint (2026-12-04)

Owner: "Στο 02: F1 και MEDIUM". Stage 04 is not accepted. Review closed fails on R6-F1 (HIGH). R6-F1 to R6-F4 go back to stage 02 for an eighth correction round (RED tests, then stage 03). The three LOW findings (R6-F5 to R6-F7) and the suspicions S1 to S9 of the sixth review stay open and out of scope.

## Owner decision at the seventh checkpoint (2026-12-04)

Owner: "Accept, commit, 05". Stage 04 is accepted on code ead6ec1. The audit passes (Evidence pass except D125v, D125x and O32 as listed; Review closed pass). R7-F1 (MEDIUM), the five LOW findings R7-F2 to R7-F6 and the suspicions S1 to S6 of the seventh review stay open and out of scope, as do the earlier LOW findings. Next: stage 05.
