# Verification: experiments, Amendment D133 (stage 04, 2026-12-22)

Status: accepted (owner, 2026-12-22: "Accept, commit, στάδιο 05"); next stage 05.

Code: working tree on a77ad6b, Julia 1.13.2, CPU only (D133 has no [local] criterion). Script: `verify/experiments-d133.jl` (environment `verify/`, `-t 14`). Raw output: `experiments-d133-verify-log.txt` (29 PASS, 0 FAIL). The script reads the frozen preregistration, the accepted panel, the manifest and the stored chunks of the stopped study run; it writes only its log.

## Evidence per criterion

| Criterion | Evidence | Result |
|-----------|----------|--------|
| D133a | `ex_d133.jl` D133a, 54 tests. The recorded `det` threshold of the four named orbits equals the formula written out in the script (relative 1e-12) | pass |
| D133b | `ex_d133.jl` D133b, 4 tests. Script, d = 4, 10, 14, 20: one entry changed by 1e-6 gives 4.7e5 to 1.9e7 times the threshold, the unchanged tangent at most 0.0014 | pass |
| D133c | `ex_d133.jl` D133c, 31 tests; `lyap-gram-schmidt` suite with criterion 6(c), 18938 tests | pass |
| D133d | Table below; all 404 items of the 12 failed chunks at 2^20 steps: no health error, no exceeded diagnostic | pass |
| D133e | Golden records and plan counts of the three studies (`ex_d125_a.jl`), in the experiments suite | pass |
| D133f | `ex_d133.jl` D133f, 13 tests. Script: 18 of 36 starts exceeded in one of 10 variants gives 18 of 36 and one warning; 2 of 36 health errors give one warning; 2 of 40 (share equal to `fail_fraction`) gives none | pass after the fix of M1 |

Full suite on the final code: 1438292 pass, 0 fail, 0 error, 12 broken. It ran as seven parallel processes that together cover every suite of `test/runtests.jl`, in a scratch environment with the test dependencies and `--check-bounds=yes`; a single `Pkg.test` had reached its 57-minute limit beside the verify script and gave no result. Aqua and JET 12 of 12, layering 2 of 2, experiments 12946. Of the 12 broken, 9 are allocation tests that skip themselves under forced bounds checks (gali 8, tangent-core 1; both suites pass them with default flags) and 3 are the known skips (integrator-catalog 2, weighted-birkhoff 1: no device).

After the LOW findings were closed the suite ran again the same way: 1438307 pass, 0 fail, 0 error, the same 12 broken. The full-length script was not rerun: the only source change is the provenance record.

## D133d: the named orbits

Largest value over the run / recorded threshold; "old" is the check before D133, at the worst handoff.

| Orbit | d | `det` (L1 and L3) | `det` over new, old | `orth` (L3) | per handoff over new, old |
|-------|---|-------------------|---------------------|-------------|---------------------------|
| 724 | 4 | 5.329e-15 / 9.607e-14 | 0.056, 1.154 | 9.059e-14 / 2.553e-11 | 0.0043, 0.215 |
| 848 | 10 | 3.775e-15 / 6.475e-13 | 0.0058, 0.787 | 2.136e-12 / 4.371e-10 | 0.0109, 1.145 |
| 931 | 14 | 3.553e-15 / 1.269e-12 | 0.0028, 0.741 | 9.390e-12 / 1.129e-09 | 0.0162, 2.474 |
| 1045 | 20 | 4.885e-15 / 2.590e-12 | 0.0019, 1.019 | 8.335e-13 / 2.802e-09 | 0.0007, 0.124 |

- Each orbit that failed exceeds an old threshold and none of the new ones. The exact determinant of the worst tangent is off by 4.4e-16 to 1.1e-15, so the residual measures the determinant formula, as the spec says.
- Over all 404 items the largest value / recorded threshold is 0.074 (`det`), 0.028 (`symp`), 0.045 (`pair`), 0.0083 (`orth`), 0.0021 (`sum`).
- Every finite `det` value stored by the stopped run came back bit for bit (73503 values; 25 were blank after a health error). D133 changed the threshold, not the computed `det`.

## One check of the script was changed after it failed

In the first full run the independent replay did not give the runner's `orth` maximum (4 FAIL). The replay multiplied a dense tangent with the frame; the runner uses the structured product, and the CGS loss is rounding, so the two differ. With the structured product orbits 848, 931 and 1045 agree bit for bit. Orbit 724 still differs by 3.5e-18. That is below eps = 2.2e-16, the unit in which |Q'Q - I| is itself rounded; its cause was not traced. The check of `orth` was therefore changed from "bit for bit" to "to eps". The `det` check stayed bit for bit.

## Independent review

A fresh subagent (Sonnet) read the spec and the code, not the implementation notes. CRITICAL 0, HIGH 0, MEDIUM 1, LOW 3.

| Id | Sev | Finding | State |
|----|-----|---------|-------|
| M1 | MEDIUM | `run_pilot.jl` `_pilot_cells` counted runs, not starts: a method that runs with several integrators, frames, modes or tau pooled them in one row, so half of the starts failing in one variant could stay under `fail_fraction` | fixed: a start counts once, exceeded if any of its runs is; evidence under D133f |
| L1 | LOW | The D133f tests had no fixture with a health error, with a share between 0 and 1, or with several variants per row | closed after acceptance: testset "D133f rows count starts ..." |
| L2 | LOW | No test covered the column count that `_clv_pilot` passes, or read the stored `orth` threshold of a chunk | closed after acceptance: two testsets under D133c |
| L3 | LOW | `reducer_provenance` of `QRSpectrum` did not hold `gw_power` | closed after acceptance: named when it is not 1 |

## Limits

- The four orbits and the 12 chunks are Float64, L1 and L3. Double64 is covered for the formula only (D133a), not at full length.
- The 564 chunks that the stopped run never reached were not run.
- The backward-error size behind the `det` threshold stays an assumption of the spec.
- No figure: every criterion has a number.
