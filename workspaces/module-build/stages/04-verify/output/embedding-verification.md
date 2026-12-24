# Verification: embedding

Spec: `../../01-spec/output/embedding-spec.md` (criteria 1 to 13, Amendment D141). Package tests: `test/embedding/runtests.jl`, 194 of 194 pass, also with bounds checks on. Oracle: `verify/embedding.jl` writes series and results, `verify/embedding-oracle.py` (SciPy 1.18.1 k-d tree, written from the spec) recomputes them. Raw output: `embedding-verify-log.txt`. All numbers below are from the code after the review fixes. CPU only, so there are no [local] GPU criteria.

## Evidence

"T" = package test, "V" = verify scripts.

| Criterion | By | Evidence | Verdict |
|-----------|----|----------|---------|
| 1 delay vectors | T | exact | PASS |
| 2 neighbours | T | 18 cases (tau 1 and 3, k 1 to 3, w 0, 1, 10) equal the 256-bit direct evaluation; I1, I2 hold | PASS |
| 3 periodic series | T | shares 101/300 and 0 exactly | PASS |
| 4 quadratic recursion | T, V | F(1) = 0.778, F(2) to F(6) = 0, dimension 2 | PASS |
| 5 quasi-periodic series | T, V | F(1) = 0.992 (V, at R_tol = 15), F(2) to F(6) = 0 | PASS |
| 6 noise | T, V | F(6) = 0.177 on the V series, no dimension selected (T) | PASS |
| 7 standard map, K = 2 | T, V | F(1) = 0.9963, F(5) = 0.0010 | PASS |
| 8 scaling | T | identical | PASS |
| 9 input errors | T | 33 assertions | PASS |
| 10 threads | T, V | 1 and 4 tasks equal; two processes with 1 and 4 threads, 126 files equal byte for byte | PASS |
| 11 element types | T | Float64, Double64, BigFloat equal | PASS |
| 12 independent oracle | V | 60 cases (5 series, k 1 to 6, w 0 and 20, about 10^4 vectors each): largest relative distance difference 0, no index differs, every share equal, no value near a threshold | PASS |
| 13 finite N | V | figure and table below; report only | reported |
| D141a to D141d | T | 64 assertions | PASS |

The oracle was checked on a copy with one distance changed by 1e-9 relative, one index by 1 and one share by 0.0001: it reports all three.

## Finite N (criterion 13)

![Share of false neighbours](embedding-finite-n.png)

R_tol = 15, A_tol = 2, observable sin x + 0.6 cos x, one orbit per K, limit p = 0.01 (dashed).

| K | N | F(1) | F(2) | F(3) | F(4) | F(5) | F(6) | selected |
|---|---|------|------|------|------|------|------|----------|
| 2 | 10^3 | 0.985 | 0.449 | 0.0702 | 0.0141 | 0.0131 | 0.0151 | none |
| 2 | 10^4 | 0.996 | 0.558 | 0.0511 | 0.0023 | 0.0010 | 0.0006 | 4 |
| 2 | 10^5 | 1.000 | 0.650 | 0.0331 | 0.0010 | 0.0001 | 0.00004 | 4 |
| 10 | 10^3 | 0.981 | 0.566 | 0.180 | 0.141 | 0.158 | 0.173 | none |
| 10 | 10^4 | 0.997 | 0.705 | 0.197 | 0.118 | 0.128 | 0.152 | none |
| 10 | 10^5 | 1.000 | 0.752 | 0.154 | 0.105 | 0.101 | 0.115 | none |

At K = 10 no dimension up to 6 is selected at any N, which confirms limit L1 of the spec for this orbit. Run time at N = 10^4 with k_max = 6: 1.9 to 3.6 s on one task, depending on machine load.

## Independent review

A fresh Sonnet reviewer read the spec, the code and the tests, not the notes. Each finding came with a run or a surviving mutant.

| # | Severity | Finding | Disposition |
|---|----------|---------|-------------|
| 1 | HIGH | an unsigned or very large window wraps around and the search reads out of bounds (process crash) | fixed, D141d |
| 2 | HIGH | an offset-indexed series gives wrong indices without an error | fixed: input error, D141d |
| 3 | HIGH | squares of very small or very large samples leave the range: wrong shares without an error; also binary16 | fixed by scaling and widening, D141c |
| 4 | MEDIUM | integer overflow of (k - 1) tau | fixed, D141d |
| 5 | MEDIUM | false-neighbour shares never tested with tau > 1 or w > 0 | tests added, D141a |
| 6 | LOW | strict limits not tested | tests added, D141b |
| 7 | LOW | the constant-series test did not reach R_A = 0 | test corrected |
| 8 | LOW | exact ties can be split by rounding | stated in the spec |
| 9 | LOW | integers above 2^53 are rounded | stated in the spec and the docstring |

The reviewer found the equations, the shift to 1-based indices, the derived claims and the citations correct, and no data race. No finding is open. The fixes were checked by the tests, the mutants and the oracle, not by a second review.

## Not checked

- The four original papers (P2 of the spec) and the proofs of Spiewak2026.
- Series longer than 10^4 against the oracle; extended precision on long series.
- More than one orbit per K in the finite-N table.
