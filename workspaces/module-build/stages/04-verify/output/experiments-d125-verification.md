# Verification: experiments, Amendments D125, D126 and D127 (stage 04)

Status: third pass, not accepted (owner decision below); return to stage 02.

## Third pass (code 5e7144f)

Third stage 04 pass. Code 5e7144f is the fourth correction round: the second-pass review's R2-F1 (HIGH) and R2-F2 to R2-F8 (MEDIUM) fixed, with Amendment D127 (end of `experiments-spec.md`: rounding term `R_sum = d sum_threshold / h`, OFLI and GALI on the new system kinds only; criteria D127a, D127b). The sections "Independent code review", "Owner decision at the checkpoint (2026-12-03)", "Independent code review, second pass" and "Owner decision at the second checkpoint (2026-12-03)" are kept verbatim from the earlier passes; the independent review of this pass is written by the orchestrator (`experiments-d125-review-3.md`). Everything above them is re-run on 5e7144f: evidence, oracles, findings, audit. No owner decision is recorded for this pass.

Date: 2026-12-03, Julia 1.13.2, code at 5e7144f. Spec: `experiments-spec.md`, "Amendment D125" (E44 to E62, R29 to R43, O28 to O35, D125a to D125x), "D126" (D126a to D126e) and "D127" (D127a, D127b). Test plan and notes as in the second pass.

Verify scripts (all in `verify/`, environment `verify/`, each under 400 lines; wc: fix4 125, misc 202, calib 90):
- `experiments-d125-suite.jl`: the (S) test files, one verbose testset per file (`-t 4 --check-bounds=yes`). Changed: `ex_d125_fix4.jl` (the RED tests of the fourth round) added to the file list.
- `experiments-d125.jl` with `-common`, `-ind`, `-est`, `-fix`, `-fix4`, `-misc`. Changed: `-fix4.jl` is new (section FIX4, below) and registered in `experiments-d125.jl`; `-ind.jl` (D125m): the OFLI columns were compared with the reducer final alone, the pre-5e7144f rule that lacks the s = 0 term (R37 item 2, R2-F2); they are now compared with the library's `ofli_total(final, ofli_initial(...))`. Result unchanged, 0 differences in 1000 henon_heiles column finals.
- `experiments-d125-calib.jl`, `-plot.py`, `-panel.jl`, `-oracle.py`: unchanged.

New section FIX4 (`experiments-d125-fix4.jl`, 125 lines). Expected values come from the spec (E58 and D127 item 1, D127 item 2, R37 item 2, E57 step text), the library (`sum_threshold`, `effective_eps`, `ofli_total`, `ofli_initial`, the reducers) and the stored files (`diagnostics/sum@threshold`, `diagnostics/pair@threshold`, running maxima, `@step_time`), not from the runner's threshold or OFLI code. Limit: the runner's G_max and M_max are run quantities; the oracle recovers `Q = G_max / tau + M_max` from the stored sum threshold by the spec formula and bounds it (Q >= 1 because a det = 1 map has M_max >= 1), it does not re-derive G_max and M_max.
- D127b: three specs (OFLI alone, OFLI inside FLI/OFLI/SALI, GALI alone with `gali_k = 2`) on a standard-map arm: `ex_plan` message checked for the member and the spec id, then `run_campaign` called on a fresh store: refusal before any computation, files counted in the store folder and manifest. The same specs on new-kind arms (OFLI on hh1; GALI on y3a and hh1) plan.
- D127a: one campaign, flow arms at h = 1/20 and 1/40 (48 verify-only hh1 starts each, N = 1048570 handoffs, method L5, k = d = 4), map arms (6 y3a, 6 ch2 starts) and a d = 4 y5 control at N = 174760, plus a d = 2 y5 control (N = 2000, in its own campaign). Every stored pair threshold is compared with `C / (t_1 h) + S` (d > 2) or `S` (d = 2); Q is recovered and bounded; the final running maxima over the thresholds give the K24 table.
- R2-F2: 100 verify-only hh1 starts, h = 1/20, tangent spec FLI/OFLI/SALI at N = 160 and 400: stored final `ofli` and `ofli1` against `ofli_total(final, ofli_initial)` from the library's own propagation of the same frame.
- R2-F4: the d = 2 control above. R2-F8: `@step_time` of every flow item (96 items). R2-F5 to R2-F7 are not given a verify oracle; they stay covered by the (S) tests `D125F5`, `D125F6`, `D125F7` (2, 2, 2 pass).

Raw output: `experiments-d125-verify-log.txt` (suite, main script, calibration, panel build, oracle, sections separated by `########`). Figure: `experiments-d125-calibration.png`. Scratch artifacts are under the session scratchpad `d125-verify3/`; nothing under `data/` was written or touched.

Run times: suite 140 s (`-t 4`, concurrent with the main script, so inflated); main script 63 s alone (`-t 12`; IND 20 s, EST 9 s, FIX 9 s, FIX4 10 s, STORE 1 s, HASH 2 s); calibration D126d 341 s total (control section 130 s) on 23 threads (wall 6 m 13 s with compilation); reduced panel build 12.0 s (20 threads, `EXV_SCR=20000`), rebuild with 4 tasks and chunk 256 20.5 s (script wall 37 s); Python oracle 0.5 s for the panel and both fixtures. The earlier passes ran on a busier machine, so times are not comparable.

## Evidence per criterion

(S) rows cite the fresh run: 3291 pass, 0 fail, 0 error (a_56, grammar 33, panel 626, items 1574, est 123, store 63, fix3 95, fix4 38, d126_bounds 683). `ex_d125_fix4.jl` (38) is new relative to the second pass; the other counts equal the second pass.

| Criterion | Evidence | Result |
|-----------|----------|--------|
| D125a (S, [full]) | `ex_d125_a.jl` 56 pass: golden plans, chunk hashes, item texts, block hashes (42), real manifests (6), fixture goldens (3), rebuilt real panels (1); full package suite per the commit message of 5e7144f (1437934 pass, 0 fail; not re-run here) | pass |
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
| D126d (V) | Study cells at full size (12 cells of the draft, plus controls y5 d = 4 and 10, chain origin N = 3 with K = 1.5 and K = 0), 100 verify-only starts or frames each (seeds EX_SEED + 67000 + j), N = 2^10, 2^12, ..., 2^20, method L5 (controls also L1). Pairing: worst C_pair (|lambda_i + lambda_(d+1-i)| N) over the 12 cells 8.70 (Y4-N3-s, N = 1024), 6.27 at Y3-a, N_1; worst ratio to the bound 0.235; default 37 gives 4.3 times margin. Controls: worst C_ctl 6.58 (y5 d = 10) for the hyperbolic ones, N-independent; the zero exponent (K = 0) grows exactly 1.00 per ln N and reaches 13.86 at N_1, ratio 0.247; default 56, margin 4.0. No bound exceeded (0 FAIL lines). Plot: `experiments-d125-calibration.png`. Re-run on 5e7144f with 100 starts: the 120 D126d lines (pairing and controls) are identical to the second pass line for line (diff of the result lines empty), so D127 changes no D126d number: the calibration measures the pairing constant and the control constant, which D127 does not touch (maps and exact-exponent controls have h = 1, and the flow cells F3 enter only through the `C_pair` term) | pass |
| D127a (S) | `ex_d125_fix4.jl` "D127a" 10 pass (d = 4, 6 at h = 1/20, 1/40; a map item; d = 2) | pass (S) |
| D127a (V) | Stored thresholds of 96 flow items (48 starts at h = 1/20 and at h = 1/40, N = 1048570), 12 map items, the d = 4 control: stored `pair` threshold equals `C / (t_1 h) + S` from the stored `sum` threshold in every item (0 off at rtol 1e-12; h = 1 for maps and the control, so those are unchanged). `Q = G_max / tau + M_max` recovered by `S h / (d 16 eps)`: flows 5.00 to 5.005 (h = 1/20) and 5.000 to 5.001 (h = 1/40), maps 13.92 (y3a) and 20.42 (ch2), control 17.19; all above 1, and the medians at the two steps agree (ratio 1.00); a threshold without the factor `1/h` would give Q h = 0.25 and 0.125. K24 table below. d = 2 and maps unchanged: see R2-F4 and the map rows of the table | pass |
| D127b (S) | `ex_d125_fix4.jl` "D125F1 and D127b" 3 pass | pass (S) |
| D127b (V) | OFLI alone, OFLI in a chain and GALI alone on a standard-map arm: `plan_run` raises `ArgumentError` "OFLI (GALI) is defined on the new system kinds only (arm `a` is of the existing k...)" naming the spec `tg` and the member, 3 of 3; `run_campaign` refuses before any computation, 0 files in the store and manifest, 3 of 3. OFLI on an hh1 arm and GALI on y3a and hh1 arms plan (3 and 6 items). An OFLI spec on a Froeschle arm is refused too, as the flow-cell rule of R34 item 3 says (my first verify arm planned it on y3a; the oracle was corrected, not the code) | pass |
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
| D127a, D127b, R2-F2, R2-F4, R2-F8 (third pass) | section FIX4, rows above; K24 table above | pass |

## Findings of the verification

- No oracle failed in this pass. The two failures met while writing the FIX4 section were errors of the verify script, not of the code: an OFLI spec on a Froeschle arm (the spec refuses it, R34 item 3) and a horizon whose N / 10 is not a multiple of tau (run block grid rule).
- V1 (verify side, fixed). The D125m oracle compared the OFLI columns with the reducer final alone, which encodes the pre-5e7144f rule (no s = 0 term). It passed on the old and passes on the new code only because the term rarely wins on those 100 orbits (R2-F2 row). Rewritten to `ofli_total`; the same lesson as the first-pass F1 oracle.
- V2 (limit of the D127a oracle). G_max and M_max of the runner are not re-derived; they enter through the stored sum threshold. A runner that stored `C / (t_1 h) + S` with a wrong but self-consistent S of the right order would pass the formula checks; the bound Q >= 1 catches a missing 1/h at h = 1/20 and 1/40 (Q h = 0.25, 0.125) but not a smaller error. The (S) test `D127a` fixes G_max = 10 and M_max = d and checks the exact values.
- V3 (observation). The review's share of 543 of 1000 starts where the s = 0 term wins is not reproduced on these starts (9 separating starts in 200 at N = 160 and 400, at h = 1/20 with the tangent frame of the item); the (S) fixture holds separating starts, so R2-F2 is not vacuous in the suite. I do not know which starts and horizon the review used.
- F2 to F9 of the first pass stand as written there (F2 manifest lacks the flow window keys; F3 R40 wording; F4 "SALI-derived L" for K = 2; F5 package test D125m does not compare some columns, the verify script does; F6 per-orbit seed rule inferred from D94; F7 study consequence, short and empty classes on the reduced panel, seen again in this run; F8 draft control gate 1e-8 below the D126 tolerance at N_1; F9 test constants use eps = 2^-52). F10 (a line of `ex_d125_items.jl` asserting `/ (it.tau * h)`) and F11 (no helper for the linear y5 control) were not re-examined; F11 still holds (the H1 oracle compares those items to their exact exponents only).

## Audit

| Check | Pass condition | Result |
|-------|----------------|--------|
| Evidence | Every acceptance criterion has a number or a plot | pass, except D125v (stage 05), D125x (not verifiable: draft preregistration) and O32 (not run) |
| Review closed | No open CRITICAL or HIGH review finding | pass: the third review has no CRITICAL or HIGH; R2-F1 to R2-F8 of the second review are closed in 5e7144f, each with a passing (S) test and, for R2-F1, R2-F2, R2-F4, R2-F8 and D127, a verify oracle (FIX4); 4 MEDIUM open (R3-F1 to R3-F4, below) |

## Not verified

- D125x: needs the frozen preregistration with machine-readable blocks (the draft has none).
- D125v: stage 05 (documents); only the early existence check in the log. The text of `schema/run-store.md` for `step_time` and for the thresholds was not read in this pass.
- O32: the BigFloat(256) QR or Benettin comparison at 50 starts per cell kind and the ForwardDiff or complex-step check of the analytic tangents were not run.
- D125e [full] counts and D125a [full] at the study's frozen inputs: no frozen inputs; reduced panel counts only. The full `Pkg.test` was not re-run in this pass (commit message figure only).
- D127a at the study's horizon and cell count: 48 starts per step at N = 1048570, not the 200 starts per cell kind of the K24 text; a d = 6 or higher flow does not exist. G_max and M_max not re-derived (V2). The study's actual step list (only 1/20 and 1/40 were run; the draft's KahanLi 8 step and h = 1/64, 1/256 of the review were not).
- R2-F5, R2-F6, R2-F7: (S) tests only. The LOW findings and suspicions of the second review are not re-examined.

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

## Owner decision at the checkpoint (2026-12-03)

Not accepted. C1 / F1: "Αλλάζει ο κώδικας": the spec stands (R38 item 1: exponents per unit time, `orth` a running maximum); the runner, the test est 36 and `schema/run-store.md` follow it. Return path: stage 02 (third D125 correction round: RED tests for C1, H1 to H5) with an owner checkpoint, then stage 03, then stage 04 again.

## Owner decision at the second checkpoint (2026-12-03)

Not accepted. Review closed fails on R2-F1. Owner: "Στο 02: F1 και MEDIUM". Return path: stage 02 (fourth D125 correction round: RED tests for R2-F1 and the MEDIUM findings R2-F2 to R2-F8) with an owner checkpoint, then stage 03, then stage 04 again. The LOW findings and suspicions are not in this round.

## Owner decision at the third checkpoint (2026-12-03)

Not accepted. The audit passes, but the owner returns the four MEDIUM findings of the third review. Owner: "Στο 02: MEDIUM". Return path: stage 02 (fifth D125 correction round: RED tests for R3-F1 to R3-F4) with an owner checkpoint, then stage 03, then stage 04 again. The LOW findings and suspicions are not in this round.
