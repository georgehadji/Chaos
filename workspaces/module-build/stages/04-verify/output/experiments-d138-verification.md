# Verification: experiments, Amendment D138 (stage 04, 2026-12-24)

Status: accepted by the owner on 2026-12-24 ("Εγκρίνω, στάδιο 05"), with the new testset and with "peak memory" in D138e read as the working set.

Code: commit d2f0ed8, Julia 1.13.2, CPU only (D138 has no [local] criterion). Script: `verify/experiments-d138.jl` (`julia -t 23 --project=.`). Raw output: `experiments-d138-verify-log.txt`. The script uses the preregistration and panel of the O34 dry run (`analysis-d136-dryrun.jl`), whose `clv` arms have the study size (window 1e5, transient cap 2e4), and writes to a scratch folder.

## Evidence per criterion

| Criterion | Evidence | Result |
|-----------|----------|--------|
| D138a | `ex_d138.jl` D138a, 16 tests | pass |
| D138b | `ex_d138.jl`, warm-up, run, rerun and pilot. Script: at most 3 orbits at once in `clv_d20` (limit 3), at most 13 in `clv_d8` (limit 13) | pass |
| D138c | `ex_d138.jl`, four stores equal. Script: both `clv_d20` chunks equal the dry run of the old code (17 and 5 threads requested) in all 881 and 977 entries compared | pass |
| D138d | Golden records and plan hashes in the experiments suite of stage 03 (12990 pass), not repeated here | pass |
| D138e | Table below: 80 orbits, 23 threads, no memory error; peak working set 5.01 GiB, free at the start 7.47 GiB | pass |

The comparison with the dry run leaves out the volatile attributes, the cost rows and the hashes that hold the code version (`item_hash` among them).

## D138e: the arm `clv_d20`

| Quantity | GiB |
|----------|-----|
| Free memory at the process start, at the session start | 7.47, 7.56 |
| bytes(orbit) by the formula | 1.11 |
| Peak working set (before the run) | 5.01 (0.34) |
| Peak committed memory (before the run) | 7.86 (2.43) |
| Lowest free memory seen | 3.96 |
| Commit left on the machine: start, lowest | 14.14, 10.06 |

- Wall time 428 s for 2 chunks. Chunk 452 took 127 s with 3 tasks. In the dry run it took 326 s with 17 threads requested, but that time was measured beside other load.
- Chunk 452 has status failed, as in the dry run: 12 orbits with a health error of kind `pilot`. This is not a memory error, and the arm is exempt from the stop rule.
- The formula counts the arrays that stay, not the short-lived ones. The working set rose by 1.56 GiB per task and the committed memory by 1.81 GiB, against 1.11 GiB. The factor f = 0.5 covers this: the committed memory rose by 5.43 GiB, 72 percent of the free memory. The margin for other programs is therefore about 28 percent, not 50.

## One check of the script was changed after it failed

The first version also required the peak committed memory to stay below the free memory at the start. In the trial on `clv_d8` it did not (7.69 against 5.74 GiB). The check was removed and the number is now only reported. Reasons: about 2.4 GiB are committed before the run starts, and committed memory is limited by RAM plus page file, not by free RAM. In `clv_d20` this check would also have failed (7.86 against 7.47 GiB). D138e does not say which measure "peak memory" is; this report reads it as the working set. On a machine without a page file the committed memory would be the measure that counts.

## Independent review

A fresh subagent (Sonnet) read the spec, the code and the tests, not the implementation notes, and ran nothing. CRITICAL 0, HIGH 0, MEDIUM 2, LOW 6.

| Id | Sev | Finding | State |
|----|-----|---------|-------|
| M1 | MEDIUM | No test had an indicator item of a d = 2 study, so a bound for the new systems alone would pass, against P2 | closed: test accepted |
| M2 | MEDIUM | No test had a group with two orbit sizes, so the bytes of the first item instead of the largest would pass | closed: same testset |
| L1 | LOW | R was tested in Float64 only | closed: same testset |
| L2 | LOW | For BigFloat `sizeof(T)` leaves out the digits, so the bound is loose; `clv_bytes` has the same convention. Every `clv` arm of the study is Float64 | open |
| L3 | LOW | Short-lived arrays are not counted | measured above |
| L4 | LOW | B counts frames that the runner does not store, so fewer tasks run than fit (reviewer's estimate: 0.3 GiB per orbit at d = 20) | open; the spec keeps B as it is, and the excess offsets part of L3 |
| L5 | LOW | The cost column of the pilot and the fallback from the device to the CPU have no test of the bound | open |
| L6 | LOW | The `capacity` of a pilot cost row reads the free memory again | open, known from stage 03 |

The new testset ("D138b the count ...", 4 tests, in `ex_d138.jl`) was run on the code and on three altered copies:

| Copy | Result |
|------|--------|
| Code as it is | 33 of 33 pass |
| Bound for the new systems only (M1) | 1 fails, in the new testset |
| Bytes of the first item (M2) | 1 fails, in the new testset |
| `8` for `sizeof(T)` (L1) | 1 fails, in the new testset |

The 29 earlier tests pass on all three altered copies.

## Limits

- One run at one level of free memory (7.5 GiB, 3 tasks). Larger task counts at d = 20 were not measured.
- The free memory is read once, at the session start.
- Not repeated here: coverage, the full suite (CI of d2f0ed8: success, run 51454412394, without the new testset), the other `clv` arms besides `clv_d8`.
- No figure: every criterion has a number.
