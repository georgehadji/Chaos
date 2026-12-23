# Verification of `analysis`, Amendment D136 (study p3-higher-dimensions-2)

Date: 2026-12-22. Code: commit `354c4c8`. State: accepted by the owner on 2026-12-23 ("Εγκρίνω, commit, 02"), with the changes of the last section. Log: `analysis-d136-verify-log.txt`. Scripts: `verify/analysis-d136-*`.

## Result

The rules of D136 are correct on every quantity checked: two Python implementations agree with the module on the dry run at 1/8 size, and every table and verdict line was produced. The dry run found one HIGH defect outside this module (memory of the covariant-vector arms in the runner) that must be handled before the study run. Criterion D136o fails with the tests of stage 03 and passes with a proposed test file.

## Evidence

| Criterion | Evidence | State |
|---|---|---|
| D136a to D136l (S) | Stage 03: 728 tests of D136; analysis suite 3435 of 3435 | pass |
| D136m (S) | Stage 03: analysis suite and quality and layering tests; CI of `354c4c8` success | pass |
| D136n, O33 (V) | First oracle on the dry run: 196 values, 74 counts and 40 exact ends equal within 1e-9; 188 of 190 bootstrap ends within 5 Monte Carlo standard errors, the other two explained below; all sub-verdicts, RP4a and RP4b equal. Second oracle, from the text alone: 167 values, 167 counts, 40 exact ends, 0 mismatches | pass |
| D136n, O33, tables | Real numbers of T1 to T15 against the oracle. Those without a stored oracle value are bootstrap ends or group values; 56 rows of T4, 208 of T5 and 18 pairs of T7 were rebuilt: 0 mismatches. The two values of the source in T2 (0.07, 0.008) are constants | pass |
| D136n, O34 (V) | 475 chunks, 15844 items, 956 orbits; 455 ok, 20 failed, all failed ones `clv` (exempt); 13.1 thread-hours. Controls under the bound 8e-4 (gate passed). T1 to T15, F1 to F4 and all verdicts written; analysis 67 s, peak 975 MB. T13 has no angles for the sets W and S of F3, with the counts of the lost orbits (finding 2) | pass, after a restart (finding 1) |
| D136o (V) | 28 defects injected. Tests of stage 03: 21 caught; "L1 used for all i", one of the five required, is not caught. With the proposed `an_hd_wiring.jl`: 27 caught; the last one (controls mixed with the panel) changes no result, because the set of panel orbits excludes the controls | fail now, pass with the proposed tests |

Bootstrap ends. The two streams differ, so the ends differ by Monte Carlo error. Two ends lie above 5 estimated standard errors: the lower end of M_W (F3, W: 0.4800 against 0.4624) and of the reported slope_4 (F3, W: 4.488 against 4.565). Both sets have 25 orbits, the statistic takes few distinct values, and the standard error is estimated too small. Other seeds of the oracle give 0.4800 for the first; 100 blocks of 10000 resamples give 4.488 to 4.565 for the second.

Sensitivity to the seed. With five seeds of the oracle, 45 of 46 verdicts do not change. H2b for the set W changes between SUPPORTED and INCONCLUSIVE: its lower end is 3.7e-4 to 7.3e-4, close to its limit. The study has one fixed seed, so its verdict is defined; the report must say so if an end is this close to a limit.

The verdicts of the dry run are not results (P143).

## Findings

| No. | Severity | Finding | Proposed |
|---|---|---|---|
| 1 | HIGH, `experiments` | The first session of the dry run ended with `OutOfMemoryError` at 452 of 475 chunks (arm `clv_d20`, 17 threads, 8.3 GB free at the start). The launch capacity (8 orbits) only groups chunks; `compute_records` starts one task per thread. The estimate is also too low: 0.49 GiB per orbit at d = 20, because `clv_bytes` does not count the result arrays; one chaotic orbit brought the whole process to 1.8 GiB. The study run uses 23 threads. The store stayed valid: the run was resumed with 5 threads | Amendment of `experiments`: at most as many tasks as orbits that fit, with the result arrays in the estimate. Without a code change: 23 threads up to the `clv` arms, then resume with 5 threads and a recorded override |
| 2 | MEDIUM, study | E91 and the preregistration keep the orbits of a failed `clv` chunk only if every reason is of kind `pilot`. In F3, 6 orbits failed with kind `unstable set`, and 82 other orbits with valid angles were lost with them; F3 has no angles for W and S. H4 decides nothing | Study Amendment A3 and E91: accept the kinds `pilot` and `unstable set`; the orbits named by a reason stay lost |
| 3 | MEDIUM | An "orthonormalisation breakdown" in a `clv` chunk leaves the chunk `ok` with non-finite values, and the module then refuses the whole analysis. Not seen in the dry run | The orbit counts as lost for H4 (one sentence in E89 and E91) |
| 4 | MEDIUM, tests | Six defects of the injection are not caught, one of them required by D136o | New file `an_hd_wiring.jl`, 20 tests |
| 5 | LOW | T15 does not count kept and lost `clv` orbits, nor missing `hint`, `cqr` and `hcqr` items (E91) | Rows added |
| 6 | LOW | The measured lambda_1 and lambda_2 of y4-n2-w are not beside 0.07 and 0.008 (preregistration, RP4) | Rows added to T2 |
| 7 | LOW | Tables and a defect file of two runs can stand in one output folder | Refuse such a folder |

Findings 3 to 7 are corrected in a copy outside the repository: 553 store tests, 56 set and value tests and the 20 new tests pass; on the dry run the output differs from that of `354c4c8` only by the added rows. Entered in the repository on 2026-12-23 (section "After the owner's decision").

Readings confirmed, no change: the window of RP4b starts from GALI = 1 because the frames are orthonormal; H2b uses one complete set of orbits for d, d_0 and E_eff (both oracles read E96 this way; proposed: one explicit sentence).

## Not verified

- Independence is partial for the first oracle: its author opened by accident a mock of the rules from stage 02. The second oracle was written by a fresh agent with a closed list of files, but has no bootstrap.
- The dry run has 956 orbits; the panel has 1287, those of y4-n6 to y4-n9 included, which A1 removed from the run (their arms `clv_d12` to `clv_d18` too). Every arm of the run block occurs in the dry run.
- The peak memory at 23 threads was not measured.
- No figure: P150 asks for the data and digests only.
- The CI failure of `12832b1` is the commit with the failing tests of stage 02, before the code.

## After the owner's decision (2026-12-23, "Εγκρίνω όλα")

| Finding | State |
|---|---|
| 1 | `experiments-spec.md`, Amendment D138 (approved, decision D138). No code yet; the study run waits for it |
| 2 | E91 changed in `analysis-spec.md`, `hd_clv_kept` and its tests follow. Study Amendment A3 is in force (decision D139) |
| 3 to 7 | In the repository: six files of `src/Analysis/`, `test/analysis/an_hd_wiring.jl`, one sentence each in E89, E91, E96 and E100 |

The dry run was analyzed again with this code. Against the corrected copy, the statistics and the decisions are equal; only H4 changes: the 82 F3 orbits of finding 2 are kept, 6 stay lost, and T13 and F4 have angles for W, S and R of F3.

Tests on this code: analysis 3512 of 3512 (run in four parts: 2763, 553, 176, 20; the 2763 tests of the other studies ran before the last edit, one line of `hd_stats.jl`, which they do not use), quality 12 of 12, layering 2 of 2. The injection and the two oracles were not run again: the statistics they compare are equal.
