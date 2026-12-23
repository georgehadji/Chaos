# Implementation notes: Amendment D136 (analysis of study p3-higher-dimensions-2)

Stage 03 of module `analysis`. New files `src/Analysis/hd_*.jl`, included in `Analysis.jl`. The dispatch of `analyze` (`p2_dispatch.jl`) and the command line (`cli.jl`) gained the new slug. A short section in `src/Analysis/CONTEXT.md` and two entries in `bench/analysis.jl`. The files of stage 02, `src/Experiments`, the preregistration and `data/` did not change; two test files and one sentence of the spec (E98) were changed with the approval of the owner.

## Files

| File | Holds |
|------|-------|
| `hd_params.jl` | `hd_read_params`, the 52 keys with types, ranges and quote checks |
| `hd_rules.jl` | labels, families, hypotheses, rule types, exact interval, bootstrap |
| `hd_stats.jl` | H1 and H2 quantities, verdicts, detection, slopes, rates, pooled histogram |
| `hd_store.jl` | one chunk file into items |
| `hd_check.jl` | input, item and missing-item checks |
| `hd_reduce.jl` | the store reduced chunk by chunk into per-orbit values |
| `hd_orbits.jl` | one record per orbit, label, derived quantities |
| `hd_decide.jl`, `hd_h1.jl`, `hd_h2.jl`, `hd_h3.jl` | statistics, H1, H2, H2c, H3, RP4 |
| `hd_tables.jl`, `hd_tables2.jl`, `hd_tables3.jl`, `hd_figs.jl`, `hd_render.jl` | T1 to T15, F1 to F4, the two output files |
| `hd_pipeline.jl` | `analyze_hd`: order of the Algorithm, gate, hashes before and after |

## Readings where the spec is silent

| Point | Reading |
|-------|---------|
| LE indicator | the est1 L1 (Benettin) series; rho reads est1 L5; reported in T9 only |
| Horizons | checked against the run block of the preregistration (its hash is in the manifest); the controls arm is also checked against N_1 |
| Gate | a control without a value for a method of the controls arm is a defect |
| Missing items | allowed only if a failed chunk has the same method, frame, integrator, horizon and cell with design class |
| Attribute mismatch of a chunk (preregistration or panel hash) | reported after the orbit checks, so that the orbit cause is named first |
| Non-finite check | state, spectrum, diagnostics values, estimator series and tables of items with status ok; not thresholds, not indicator series |
| RP4b window | absolute GALI values as in the spec (the preregistration says "of its start") |
| RP4 part a | an orbit without slopes does not pass |
| H2b | d, d_0 and E_eff share one resample (the stream label of d) |
| H4 slope | least squares of log10 F on log10 theta over bin edges from 1e-4 to 1e-1 |
| H4 quantiles | linear interpolation in log10 theta between bin edges |
| Transient cap bound | n_f < transient_factor times n_star |
| Preregistration hash refusal | the study wraps the shared message so that it names "header hash"; other studies keep theirs |
| Command line help | with no preregistration the old usage text is followed by the usage line of this study; with a preregistration of another study it is unchanged |

## Corrections after the review of the first version

The first version passed all 672 tests. A reading of the code against the preregistration found four defects; all are corrected in `src/`.

| Defect | Effect | Correction |
|--------|--------|------------|
| H2a unpacked its sets in the wrong order (R as W, W as S, S as R) | M_W, M_W / M_S and the median of sigma were those of other sets; the verdict of H2a was wrong | `hd_h2.jl`: the sets are named in the order they are unpacked |
| LE was a member of I_X | U, A_min and Q read one indicator too many. E98 says "six members on maps and seven on F3"; the preregistration (H3, M5) lists five, and six on F3, without LE | `hd_orbits.jl`: I_X of the preregistration; E98 is corrected (owner, 2026-12-22) |
| H2a and H3a on the two parts of W were not reported (study Amendment A1, item 2) | missing rows | variants W1 and W2 of M_W, M_ratio, U and A_min, without a rule |
| The standard error of the GALI slopes was not reported (M7) | missing columns | T12 |

After the corrections the point value of every decision statistic (H1 to H3, H2c, RP4) was computed a second time from the fixture store with HDF5 alone and agrees within 1e-10. The stage 02 tests did not find the first defect because they compare Q_agr, d, slope_2 and f_a only. `an_hd_sets.jl` and `an_hd_values.jl` cover it (approved by the owner on 2026-12-22).

JET reported nine possible type errors in the new code (a `nothing` branch, a file handle of unknown kind, a `join` of unknown type). They were corrected without a change of any result.

## Test results (final code)

| Suite | Pass | Fail | Error | Broken |
|-------|------|------|-------|--------|
| analysis (all studies, D136 included) | 3435 | 0 | 0 | 0 |
| quality (Aqua, JET) and layering | 14 | 0 | 0 | 0 |
| experiments (before the JET corrections, which are in `src/Analysis` only) | 12961 | 0 | 0 | 0 |
| the 23 other module suites (same remark) | all | 0 | 0 | 3 (not of this module: 2 integrator-catalog, 1 weighted-birkhoff) |
| `an_hd_sets.jl` and `an_hd_values.jl`, run apart | 56 | 0 | 0 | 0 |

Before the code existed, the same analysis suite had failures in the `an_hd_*` files only.

Coverage of the 17 `hd_*` files by the D136 tests: 100 percent of the recorded lines (1094 lines; a line with several branches counts as run when one branch runs).

The last full run of the analysis suite was made before the two added test files were registered; they and the D136 files of stage 02 pass together (728 checks).

## Performance (bench/analysis.jl, this machine, 1 thread, 5 samples, other work running)

| Benchmark | Minimum |
|-----------|---------|
| bootstrap of the median, 700 orbits, 1e4 replicates | 296 ms |
| exact interval, 700 orbits | 0.88 ms |

## Constants that have no key in the parameter table

`HD_RATE_WINDOW`, `HD_RATE_POINTS` (E100, RP4b), `HD_H4_WINDOW` (E100), `HD_H4_Q` (E100), `HD_F3_Q` (E101), `HD_THRESHOLDS` (E100), `HD_REF_ARM` (E96), `HD_EST` (E96), `HD_KL`, `HD_PEFRL`, `HD_QS` (E97).

## Known limits

| Item | Note |
|------|------|
| A chunk hash is the plan hash | the bytes of a chunk are not compared with the manifest; all inputs are hashed before and after the run |
| Performance at the size of the real study | not measured; the fixture run takes about 82 s, 98 per cent of it compilation |
| Command line of this study | no test in `test/analysis`; checked by hand on the fixture copy with a study layout (same tables bytes with 2 and 6 threads) |
| Size of the tables file | 1.4 MB on the fixture, mostly T9, F1 and F3; larger on the real study |

## Changes at stage 04 (owner, 2026-12-23, "Εγκρίνω όλα")

| File | Change |
|---|---|
| `hd_check.jl`, `hd_reduce.jl` | a `clv` orbit with the flag `breakdown_tau` is not a refusal; it is lost for H4 alone |
| `hd_stats.jl` | `hd_clv_kept` accepts the kinds `pilot` and `unstable set` |
| `hd_h3.jl`, `hd_tables.jl` | medians of lambda_1 and lambda_2 of y4-n2-w in T2 |
| `hd_tables3.jl` | T15 counts missing `hint`, `cqr`, `hcqr` items and kept and lost `clv` orbits |
| `hd_pipeline.jl` | an output folder with the files of the other outcome is refused |
