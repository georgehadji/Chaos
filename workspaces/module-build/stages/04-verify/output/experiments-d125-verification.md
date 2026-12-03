# Verification: experiments, Amendments D125 and D126 (stage 04)

Status: second pass, not accepted (owner decision below); return to stage 02.

## Second pass (code b9e54d7)

This is the second stage 04 pass, after the third correction round (findings C1 and H1 to H5 of the first pass fixed in b9e54d7). The independent review of this pass is merged by the orchestrator (`experiments-d125-review-2.md`); the sections "Independent code review" and "Owner decision at the checkpoint" below are the first pass's, kept verbatim. Everything above them is re-run on b9e54d7: evidence, oracles, findings, audit.

Date: 2026-12-03, Julia 1.13.2, code at b9e54d7. Spec: `experiments-spec.md`, "Amendment D125" (E44 to E62, R29 to R43, O28 to O35, criteria D125a to D125x) and "Amendment D126" (D126a to D126e). Test plan: `experiments-test-plan.md`, "Amendment D125" and "D126". Notes: `experiments-d125-impl-notes.md`.

Verify scripts (all in `verify/`, environment `verify/`, each under 400 lines):
- `experiments-d125-suite.jl`: fresh run of the (S) test files, one verbose testset per file (`-t 4 --check-bounds=yes`). Changed in this pass: `ex_d125_fix3.jl` (the RED tests of the third correction round) added to the file list.
- `experiments-d125.jl` with `-common.jl`, `-ind.jl`, `-est.jl`, `-fix.jl`, `-misc.jl`: D125m at full size, O33, O34, the cqr series reading (R38, E59), H1, H2, H3, H5 (section FIX), O35, O30, D125u source search, D125v check. Changed in this pass: `-est.jl` (the cqr series oracle rewritten to the spec, see below), `-fix.jl` new, `experiments-d125.jl` (section FIX registered).
- `experiments-d125-calib.jl` and `experiments-d125-plot.py`: D126d (unchanged).
- `experiments-d125-panel.jl` and `experiments-d125-oracle.py`: D125w, O29 (unchanged; Python standard library only).

Raw output: `experiments-d125-verify-log.txt` (suite, main script, calibration, panel build, oracle; sections separated by `########`). Figure: `experiments-d125-calibration.png`. Scratch artifacts are under the session scratchpad `d125-verify2/`; nothing under `data/` was written (the H3 oracle reads three tracked manifests under `workspaces/study/stages/03-run/output/`).

Run times: suite 4 m 47 s (-t 4); main script 2 m 40 s (IND 62 s, EST 30 s, FIX 30 s, STORE 3.5 s, HASH 5.9 s, -t 12); calibration 550 s of work on 23 threads (wall 12 m 11 s with compilation; the control section 218 s); reduced panel build 23.0 s (20 threads), rebuild with 4 tasks and chunk 256 39.4 s; oracle 0.6 s.

### What changed in the oracles

- EST, "cqr series reading": written for the old semantics in the first pass (it measured the factor t and a non-monotone `orth`, finding F1). Now it derives the expected values from the spec (R38 item 1, E59) and the library's per-Q-step series (`propagate_cqr_series`, `every = 1`): `lambda<j>(n) = l_j(n) / (n h)` at every target (relative 1e-13), the last row equals the library's final `lambda` and `Emax` bitwise, `orth(n)` equals the running maximum over all Q-steps up to `n` of the library's defect `E` (bitwise) and is non-decreasing. The old check "stored series equals the library loop (l and E) bitwise" encoded the pre-fix runner and was removed. The bias line against the discrete L5 now compares per unit time directly and is gated at 0.1 as a unit sanity bound (a wrong unit is off by t = 125).
- FIX (new): H1 (tau = 1, 2, 4 on maps, flow and controls against the library's per-step lambda divided by h and against tau = 1), H2 (two arms differing only in `vectors`), H3 (manifest defaults against the key sets of the three real manifests), H5 (backend table under cpu, gpu, auto with a simulated functional device on a plan holding spectra, tangent specs, cqr and clv).

## Evidence per criterion

(S) rows cite the fresh run: 3253 pass, 0 fail, 0 error (a_56, grammar 33, panel 626, items 1574, est 123, store 63, fix3 95, d126_bounds 683). The (S) file `ex_d125_fix3.jl` (H1: 80, H2: 10, H3: 2, H4: 1, H5: 2) is new relative to the first pass; `ex_d125_est.jl` has 123 (was 105).

| Criterion | Evidence | Result |
|-----------|----------|--------|
| D125a (S, [full]) | `ex_d125_a.jl` 56 pass: golden plans, chunk hashes, item texts, block hashes (42), real manifests (6), fixture goldens (3), rebuilt real panels (1); full package suite per the commit message of b9e54d7 (1437896 pass, 0 fail) | pass |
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
| D125l, D126c | items "D125l" 1032 (1000 spectra at d = 4, 6, 10, thresholds in the D126 form, flags, drift) | pass |
| D125m (S, V) | suite "D125m" 65; verify, 50 orbits per kind (froeschle, chain N = 2, henon_heiles; verify-only seeds EX_SEED + 68000): 700 (Y3), 700 (chain), 1000 (F3) column finals (SALI, FLI, fli1, SALI.L, MEGNO Y, Ybar, Ybar20, GALI G_2..G_4 and L, OFLI ofli, ofli1) equal the library reducers, 0 differences. G_2 of a GALI K = 2 item against SALI sqrt(1 - SALI^2 / 4) on 2500 rows of 150 orbits: max abs difference 4.4e-16 (bound 64 eps = 1.4e-14), relative 4.2e-14 where SALI >= 1e-3 | pass |
| D125m (V) = O33 | 20 regular starts of Y4 N = 2 (K = -1, eps = 0.3, amplitude 0.3), 20000 handoffs through the runner, slope of ln G_k on ln n over [1e3, 2e4]: median (G_2, G_3, G_4) = (-0.018, -1.98, -3.93); 18 of 20 within 0.4 of (0, -2, -4) with min G_2 >= 0.05 (90 percent; gali spec 70 percent, D108g 50 percent) | pass |
| D125n | est "D125n" 72 (library loop bitwise, targets, refusals, orbit equals L5, guard, sixth reason, cqr columns per unit time and running maximum). Verify oracle: CQR-R38 below | pass |
| D125o | est "D125o" 27 and 24 | pass |
| D125p | store "D125p" 16 | pass |
| D125q | store "D125q" 8; layout also read by O35 below | pass |
| D125r | store "D125r" 10 | pass |
| D125s | store "D125s" 13 | pass |
| D125t | store "D125t" 16 | pass |
| D125u | suite "layering and entry point" 4 pass. Source search of `src/Experiments` (55 files, 15 patterns for the draft's seed, sizes, horizons, energies, cell parameters, rule values, gate): 0 hits for 13; 2 listed hits judged by hand: `run_systems_record.jl:203` (the allocation probe `hot_loop_bytes` uses its own fixture parameter text "1/12", the same number as the draft's F3-E12 energy; not a study value, a probe fixture) and `run_indicator_record.jl:384`, `run_record.jl:318` (1e-8 pair separation of the older stretching and pair code, unrelated to the control gate). The stage 05 text of the D49 criterion 28 list was not checked (stage 05) | pass, with the listed hits |
| D125v | stage 05. Early look: `schema/run-store.md` has "Added by Amendment D125", `decision-log.md` has D125 and D126 rows, `src/Experiments/CONTEXT.md` names the scheme and `run_systems_estimators.jl`; the study's P1 closure not checked (draft, no amendment yet) | not verified (stage 05) |
| D125w | Reduced real panel from the draft's 12 cells (n_start 1024, scr_steps 20000, quota 8 per class, d_fraction 1/10, d_min 2, 3 controls; assumptions listed in the log): 179 orbits (176 drawn). O29 Python oracle: 0 differences in points, accepted starts (p1 bitwise), pairs consumed and rejected (F3-E8 1311 / 287, F3-E12 1568 / 544), draws, ids, in_D, cell and orbit seeds, start decimal texts, controls' exact exponents, pool counts, class-bit hash: 103 PASS, 0 FAIL. Fixtures A and B: 38 PASS each. The reduced panel has short and empty classes (for example y4-n3-s, y4-n4-w, y4-n5-w R empty; y3-b R 3 of 8; f3-e12 C 1 of 8) | pass |
| D125x | the preregistration is a draft with no machine-readable blocks: the real panel and plan cannot be built from a frozen input | not verifiable now |
| D126a | `ex_d126_bounds.jl` 202 pass; and D126d below | pass |
| D126b | 433 pass; and D126d below | pass |
| D126c | covered by "D125l" (1032) | pass |
| D126d (V) | Study cells at full size (12 cells of the draft, plus controls y5 d = 4 and 10, chain origin N = 3 with K = 1.5 and K = 0), 100 verify-only starts or frames each (seeds EX_SEED + 67000 + j), N = 2^10, 2^12, ..., 2^20, method L5 (controls also L1). Pairing: worst C_pair (|lambda_i + lambda_(d+1-i)| N) over the 12 cells 8.70 (Y4-N3-s, N = 1024), 6.27 at Y3-a, N_1; worst ratio to the bound 0.235; default 37 gives 4.3 times margin. Controls: worst C_ctl 6.58 (y5 d = 10) for the hyperbolic ones, N-independent; the zero exponent (K = 0) grows exactly 1.00 per ln N and reaches 13.86 at N_1, ratio 0.247; default 56, margin 4.0. No bound exceeded (0 FAIL lines). Plot: `experiments-d125-calibration.png` | pass |
| D126e | `ex_d126_bounds.jl` "D126e" 48 pass | pass |


## Oracles

| Oracle | Evidence | Result |
|--------|----------|--------|
| O28 | `ex_d125_a.jl` 56 pass, golden records unchanged | pass |
| O29 | D125w above | pass |
| O29a | D125f "draw and subset D" (hand tables) 74 pass | pass |
| O30 | Platform `sha256sum` (stdin): 63 stream texts (E46, E48, E51, E53, E56, R43 pilot texts) equal the module's seeds (0 differ); 63 of 63 item texts of a plan holding spectra, cqr, clv and indicator items give the plan's item hash (0 differ); 27 spectrum items rebuilt by the test helper from the E55 lines hash equal | pass |
| O31 | analytic spectra at 1024 bits: suite D125g, D126b, D125s (pass); pairing and sum at rounding level in D125l | pass (S) |
| O32 | independent BigFloat(256) QR, ForwardDiff: not run | not verified |
| O33 | see D125m (V) | pass |
| O34 | Angle summary and histogram recomputed from the stored `theta_min` series: 0 differences in 51 values; `lambda_fwd` equal between summary and series item. cqr series (6 items, orders 2 and 4, 2000 steps, h = 1/16, t = 125): `lambda<j>` equals `l_j / (n h)` of the library series at every target, 6 of 6 items bitwise (largest relative difference 0); last row equals the library's final `lambda` (6 of 6) and `Emax` (6 of 6) bitwise; `orth` equals the running maximum of the per-Q-step E at every target (6 of 6 bitwise) and is non-decreasing (6 of 6). Stored cqr `lambda_1` minus the stored discrete L5 `lambda_1` of the same orbit (per unit time): order 2 -1.3e-3, 1.0e-2, 2.0e-2; order 4 4.6e-6, 2.6e-3, -8.5e-3 (max 0.0199; bound 0.1 is a unit sanity gate, the values are the measurand of H2c) | pass |
| O35 | 32 chunk files of a campaign with spectra, indicators, cqr and clv items read by HDF5.jl: 163 root attribute, 18 cqr, 6 clv-no-energy, 32 clv, 54 orbit attribute and 210 dataset checks, 0 violations. `h5dump -H` (HDF5_jll): 552 datasets equal HDF5.jl's 552 in names, element types, attribute names and file extents (reverse of the Julia shape, as the schema's "Axis order" says) | pass |
| H1 (second pass) | Campaign with tau = 1, 2, 4 on Y3, chain N = 2, F3 and controls with `h1_check` completes (a tau-fold small value would stop it). 33 of 33 non-linear items: stored last row equals the library's per-map-step `lambda / h` bitwise (largest difference 0). tau = 2 and 4 against tau = 1 of the same orbit, method, integrator: 1.3e-15 and 4.0e-14 (bound 1e-8; a factor tau error is O(1)). 12 control items within the D126 item 2 tolerance, 0 outside | pass |
| H2 (second pass) | Arms `v2` (vectors = 2) and `vd` (vectors = d = 4) on Y3 and the chain: campaign complete; 8 of 8 chunks hold one `vectors` value and no repeated (orbit, method, tau); 12 (orbit, vectors) pairs for 6 orbits, each with the arm's column count and its last row bitwise equal to the library's `lambda` at k = vectors | pass |
| H3 (second pass) | A fresh manifest of an existing-kind campaign has neither `pairing_const` nor `control_const` in `defaults`; its `defaults` key set equals that of the real p1, p2 and p3 manifests (empty differences both ways, 3 of 3). The new-kind campaign manifest holds 37 and 56 | pass |
| H5 (second pass) | Backend table of a plan with spectra, tangent specs, cqr and clv (10 rows) under a simulated functional device: request cpu: 10 of 10 rows cpu with empty reason; gpu: 10 of 10 cpu with `FALLBACK_REASONS[6]`; auto: 10 of 10 cpu with `FALLBACK_REASONS[6]` | pass |
| H4 (second pass) | (S) only: `ex_d125_fix3.jl` H4, allocation of a cqr item grows by at most 100 kB from horizon 1000 to 4000 (1 pass); no verify oracle | pass (S) |

## Findings of the verification

- F1 (first pass: cqr series columns, spec R38 item 1, E59, E57): closed. On b9e54d7 the stored `lambda<j>` is the exponent per unit time `l_j / (n h)` and `orth` the running maximum of the defect, both bitwise against the library series (O34 above); the first-pass oracle, which measured the factor t = 125, was rewritten to the spec and now passes. The test-plan reading U13 stays as recorded in the first pass (it is wrong) and `schema/run-store.md` is the stage 05 text to check.
- F2 to F9 of the first pass concern code and wording that this correction round did not touch; they are not re-examined and stand as written in the first pass (F2 manifest lacks the flow window keys; F3 R40 wording: orbit-group attributes, `clv` without `diagnostics/energy`, `winding` absent in lifted mode, histogram order; F4 "SALI-derived L" undefined for K = 2, G_2 used instead; F5 package test D125m does not compare MEGNO, `SALI.L`, `FLI.fli1` columns, the verify script does; F6 per-orbit seed rule inferred from D94, so that part of O29 is not independent; F7 study consequence, short and empty classes on the reduced panel, still seen: y4-n4-s regular 0 of 1024, f3-e12 chaotic 1; F8 draft control gate 1e-8 below the D126 tolerance at N_1; F9 test constants use eps = 2^-52).
- F10 (new, test side). `test/experiments/ex_d125_items.jl` line 140 still asserts `lam[r, :] == direct ./ (it.tau * h)`. It passes because that campaign has tau = 1 only; after H1 the rule is `/ h` (E57). No failing test, but the assertion contradicts the fixed code for tau > 1 (the new `ex_d125_fix3.jl` H1 covers tau > 1).
- F11 (verify side). The test helpers have no builder for the `linear` y5 control system, so the H1 verify oracle compares those control items to their exact exponents only (the library comparison covers the 33 maps and flow items). The y5 controls are in the tolerance check (12 of 12 control items).
- No oracle failed in this pass.

## Audit

| Check | Pass condition | Result |
|-------|----------------|--------|
| Evidence | Every acceptance criterion has a number or a plot | pass, except D125v (stage 05), D125x (not verifiable: draft preregistration) and O32 (not run) |
| Review closed | No open CRITICAL or HIGH review finding | FAIL: the first-pass C1 and H1 to H5 are closed (fixed in b9e54d7, each with a passing oracle above; H4 by the (S) test only); the second-pass review has one open HIGH, R2-F1 (below) |

## Not verified

- D125x: needs the frozen preregistration with machine-readable blocks (the draft has none).
- D125v: stage 05 (documents); only the early existence check in the log. The D49 criterion 28 list text is stage 05, and `schema/run-store.md` line about the cqr columns was not read in this pass.
- O32: the BigFloat(256) QR or Benettin comparison at 50 starts per cell kind and the ForwardDiff or complex-step check of the analytic tangents were not run.
- D125e [full] counts and D125a [full] at the study's frozen inputs: no frozen inputs; reduced panel counts only.
- No [local] criterion exists (R41: all new items run on CPU); `verify/gpu.jl` not run. H5 is a backend-table check with a simulated device, not a device run.
- H4 memory: no verify-side oracle (the (S) allocation test only); the E62 charge of about 15 kB per orbit at 2^20 was not measured here.
- Process-level 1, 4, 23 thread comparison of the panel: only 20 versus 4 tasks with another chunk was run here; 1, 4, 23 are in the suite (D125h).
- The cqr oracle covers 6 items on 3 chaotic F3 starts (orders 2 and 4); the clv items were not re-derived beyond O34.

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

## Owner decision at the checkpoint (2026-12-03)

Not accepted. C1 / F1: "Αλλάζει ο κώδικας": the spec stands (R38 item 1: exponents per unit time, `orth` a running maximum); the runner, the test est 36 and `schema/run-store.md` follow it. Return path: stage 02 (third D125 correction round: RED tests for C1, H1 to H5) with an owner checkpoint, then stage 03, then stage 04 again.

## Owner decision at the second checkpoint (2026-12-03)

Not accepted. Review closed fails on R2-F1. Owner: "Στο 02: F1 και MEDIUM". Return path: stage 02 (fourth D125 correction round: RED tests for R2-F1 and the MEDIUM findings R2-F2 to R2-F8) with an owner checkpoint, then stage 03, then stage 04 again. The LOW findings and suspicions are not in this round.
