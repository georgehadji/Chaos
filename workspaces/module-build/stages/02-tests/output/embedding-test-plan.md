# Test plan: embedding

Spec: `../../01-spec/output/embedding-spec.md` (approved 2026-12-24). Tests: `test/embedding/runtests.jl`, one file, 11 testsets, 130 assertions. Base seed 20261012 (`_config/numerics-defaults.toml`, key `seed`), StableRNGs. No published value is used: every expected number is derived in the spec or computed directly.

## Criterion to test

| Criterion | Test (testset) | What it checks |
|-----------|----------------|----------------|
| 1 | "AC1 delay vectors" | exact vectors at k = 3, tau = 4; k = 1 returns the series |
| 2, I1, I2 | "AC2 neighbours equal the direct evaluation" | 500 uniform samples, k 1 to 3, w 0, 1, 10, tau 1 and 3, against a direct 256-bit evaluation: same index, distance within 4 eps relative; window respected; distance monotone in w and k; constant series gives the smallest admissible index; default L |
| 3, I4 | "AC3 periodic series, exact shares" | shares 101/300 and 0 exactly; E5; constant series; an 8-sample square wave with R_A = 1/2 exactly, which fixes the divisor N and the strict inequality of E4 |
| 4, I5 | "AC4 quadratic recursion" | shares, selected dimension 2, largest ratio below the derived Lipschitz bound |
| 5, I5 | "AC5 quasi-periodic series" | shares at R_tol = 2, largest ratio below the derived bound |
| 6 | "AC6 noise is not accepted" | share at least 0.1 for every k, no dimension selected, first condition alone at most 0.01 at k = 6; A_tol = Inf equals the first condition alone |
| 7 | "AC7 chaotic standard map" | K = 2, shares at k = 1 and k = 5 |
| 8, I3 | "AC8 scaling by a power of two" | factors 2^-20 and 2^20: same indices, same result |
| 9 | "AC9 input errors" | every input error; both sides of L = 2w + 2; tau, w, r_tol and a_tol have no default |
| 10 | "AC10 result independent of the number of tasks" | 1 and 4 tasks bitwise equal |
| 11 | "AC11 element types" | Float64, Double64 and BigFloat give the same result; element type kept |
| 12, 13 | none (stage 04) | independent SciPy oracle; finite-N report and run time |

## Assumed API

Submodule TimeSeries, exported through `Chaoslab`. Series: any `AbstractVector{<:Real}`. Indices are 1-based. Input errors are `ArgumentError`.

| Name and signature | Contract |
|--------------------|----------|
| `delay_vectors(s, k, tau)` | `k` x `N - (k-1) tau` matrix, one delay vector per column (E1) |
| `nearest_neighbours(s, k; tau, w, L = N - (k-1) tau, ntasks = Threads.nthreads())` | named tuple `(index, distance)` over the first `L` vectors (E2, E3) |
| `false_neighbours(s; tau, w, kmax, r_tol, a_tol, p, ntasks = Threads.nthreads())` | named tuple `(share, share_ratio, share_size, n, dimension)`: F(k), the shares of the two conditions of E4, the number of vectors, each a vector over k = 1 .. kmax; `dimension` is the selected k or `nothing` (E6) |

## Readings of the spec

- R1. Criterion 6 asks for F(6) with A_tol = Inf at N = 10^4. The test reads it from `share_ratio`, and checks on 1000 samples that A_tol = Inf gives the same numbers, to save one full run.
- R2. Criterion 8 uses k_max = 3 on the full series of criterion 4, and compares indices at k = 2.
- R3. Criterion 10 says threads. The test varies the number of tasks in one process; stage 04 repeats it with 1 and 4 threads in separate processes.
- R4. Criterion 11 uses the short series of criterion 3, as the spec says; long series in extended precision are not tested.

## RED log

Command: `julia --project=. -t2 <scratchpad>/em_red.jl` (loads Test and Chaoslab, includes the suite), 12 s. Result: 0 pass, 32 Fail, 11 Error. The 11 errors are `UndefVarError` on `delay_vectors`, `nearest_neighbours` or `false_neighbours`, one per testset. The 32 failures are the error tests of criterion 9, where the thrown `UndefVarError` is not the expected exception. No parse error and no error inside a helper.

## Check of the tests themselves

- Against a throwaway reference in the scratchpad (not in the repository): 130 of 130 pass, about 12 s with compilation.
- Eight deliberate errors in that reference: seven are caught (last index at ties, window off by one, divisor N - 1, squared distance, second condition ignored, k_max in place of "none", wrong next coordinate). The eighth, 0/0 left as NaN, gives the same result, because a comparison with NaN is false.

## Amendment D141 (2026-12-24)

Four testsets added to `test/embedding/runtests.jl`; the suite now has 194 assertions. One earlier line changed: the constant series of "AC3" is 0.5 instead of 0.7, because the computed standard deviation of 0.7 repeated is 1.1e-16 and not 0, so E5 with R_A = 0 was not reached.

| Criterion | Test (testset) |
|-----------|----------------|
| D141a | "D141a shares with delay and window equal the direct evaluation" |
| D141b | "D141b strict limits" |
| D141c | "D141c range and input type of the series" |
| D141d | "D141d extreme arguments" (a small offset-indexed vector type is defined in the test file) |

RED on the stage 03 code, with bounds checks on: 165 pass, 17 Fail, 3 Error, all in D141c and D141d. D141a and D141b pass there: they close gaps of the suite, not errors of the code. Eight deliberate errors in the final code (gap without tau, window ignored, three non-strict limits, no scaling, distance not scaled back, no index check) are all caught.
