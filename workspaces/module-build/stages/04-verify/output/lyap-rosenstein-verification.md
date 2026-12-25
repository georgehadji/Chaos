# Verification: lyap-rosenstein

Spec: `../../01-spec/output/lyap-rosenstein-spec.md` (criteria 1 to 14, Amendment D143). Package tests: `test/lyap-rosenstein/runtests.jl`, 220 of 220 pass with bounds checks on. Oracle: `verify/lyap-rosenstein.jl` writes series and curves, `verify/lyap-rosenstein-oracle.py` (SciPy k-d tree, written from the spec) recomputes them. Raw output: `lyap-rosenstein-verify-log.txt`. Criteria 1 to 12 were run on the code after the review fix. The report part (a) and (b) of criterion 14 ran on the code before it; the fix changes slopes in binary64 by at most 2.2e-17 and curves not at all. CPU only, so there are no [local] GPU criteria.

## Evidence

"T" = package test, "V" = verify scripts.

| Criterion | By | Evidence | Verdict |
|-----------|----|----------|---------|
| 1 geometric series | T | ln 2 and -ln 2 within 16 eps | PASS |
| 2 case by hand | T | pairs and counts equal the hand-derived ones | PASS |
| 3 direct evaluation | T | 12 cases, 256-bit; I1 to I3 hold | PASS |
| 4 logistic recursion | T, V | within 0.002 of ln 2 (T); 0.69350 at k = 1 and 2 (V) | PASS |
| 5 Henon recursion | T | within 2% of the tangent exponent | PASS |
| 6 regular orbits | T, V | at most 6.5e-7 for k = 2, 3, 5 (V) | PASS |
| 7 noise | T | slope at least 0.9 over steps 0 to 3, at most 0.01 over 4 to 14 | PASS |
| 8 scaling | T | factors 2^-600 to 2^600: same pairs and counts | PASS |
| 9 input errors | T | 39 assertions | PASS |
| 10 threads | T, V | task counts 1, 4, 3000 equal; two processes with 1 and 4 threads, 201 files equal byte for byte | PASS |
| 11 element types | T | binary64, double-double, arbitrary precision within 16 eps; binary32 equals binary64 | PASS |
| 12 independent oracle | V | 64 cases (8 series, k = 1, 2, 3, 5, w = 0, 9): same pairs and counts, no near tie; curves within 3.6e-15, slopes within 1e-15 | PASS |
| 13 program of the authors | - | dropped by the owner on 2026-12-25 (R7): the program was not downloaded or read | DROPPED |
| 14 short series, local slopes, time | V | figure and tables below; report only | reported |
| D143a, D143b | T | 12 assertions | PASS |

The oracle was checked with eight deliberate changes to a copy of the library files (curve and slope by 2e-10, a count, a pair, a pair inside the window, indices from 1, a short curve, another range): it reports all eight.

## Short series (criterion 14a)

Error in % of the exponent (ln 2; tangent exponent for Henon), 20 segments of one orbit, w = 9. The range is ours: the source does not state its ranges, and gives one series per case.

| System, range | N | k | mean | worst | within 10% | source, Tables II and III |
|---|---|---|---|---|---|---|
| logistic, 0 to 3 | 100 / 200 / 500 | 2 | 0.3 / 0.3 / -0.3 | 7.7 / 3.2 / -2.1 | 20 / 20 / 20 | -4.9 / 1.7 / -1.0 |
| logistic, 0 to 3 | 500 | 1 / 3 / 4 / 5 | -0.3 / -0.3 / -0.4 / -1.0 | -2.3 / -2.0 / -2.0 / -3.6 | 20 each | -2.6 / -1.9 / -1.9 / -6.1 |
| Henon, 0 to 6 | 100 / 200 / 500 | 2 | -10.4 / -8.1 / -4.6 | -31.5 / -23.7 / -9.5 | 9 / 13 / 20 | 1.9 / -0.5 / -1.4 |
| Henon, 0 to 6 | 500 | 1 / 3 / 4 / 5 | 46.1 / -6.6 / -8.1 / -9.5 | 54.5 / -11.9 / -13.7 / -15.7 | 0 / 17 / 14 / 11 | -53.3 / -2.9 / -4.5 / -6.2 |

- Logistic: the errors of the source are at most 0.3 points above our worst case, except at k = 5 (-6.1%, our worst -3.6%).
- Henon: our mean is lower than the value of the source in every case with k >= 2. The curve bends within the range, so the result depends on the range. The single values of the source lie inside our spread for k = 2, but its accuracy at N = 100 is not typical of a fixed range: 11 of 20 segments are off by more than 10%.
- Henon at k = 1 fails in both, with opposite signs: a range from step 0 takes in the steep first step, the range 1 to 8 gives 0.262 (-37%).

## Local slopes on the standard map (criterion 14b)

![Local slope over tangent exponent](lyap-rosenstein-finite-n.png)

Observable sin x + 0.6 cos x, w = 9, S(i+1) - S(i) divided by the tangent exponent of the same samples, median of 4 chaotic orbits. Dashed: the samples of the first orbit in random order. Grey: steps 0 to k - 1, where a vector still shares samples with the pair that the search made close.

| K | k | N | steps 0 to 7 | random order, steps 0 to 7 |
|---|---|---|---|---|
| 2 | 3 | 10^4 | 1.30 1.18 1.04 0.92 0.86 0.74 0.64 0.48 | 5.63 1.57 0.70 0.01 0.00 -0.01 -0.01 -0.02 |
| 2 | 3 | 10^5 | 1.04 1.12 1.04 0.98 0.98 0.93 0.86 0.76 | 7.52 1.67 0.73 0.00 0.01 -0.01 0.00 0.00 |
| 2 | 5 | 10^5 | 0.45 0.80 0.95 1.00 0.98 0.92 0.84 0.74 | 3.66 1.36 0.69 0.43 0.31 0.00 0.00 0.00 |
| 10 | 3 | 10^4 | 0.92 0.71 0.43 0.20 0.08 0.03 0.01 0.00 | 1.57 0.43 0.19 0.00 0.00 0.00 0.00 0.00 |
| 10 | 3 | 10^5 | 0.84 0.89 0.64 0.36 0.19 0.08 0.04 0.01 | 2.06 0.45 0.20 0.00 0.00 0.00 0.00 0.00 |
| 10 | 5 | 10^5 | 0.69 0.64 0.40 0.25 0.16 0.08 0.03 0.01 | 1.00 0.37 0.19 0.12 0.08 0.00 0.00 0.00 |

- L1 confirmed: K = 10 has no constant slope up to N = 10^5. The values of the spec at N = 10^6 were not repeated.
- L2 confirmed: K = 2, k = 3 has a slope within 7% of the exponent at steps 2 to 5 for N = 10^5, and none for N = 10^3. At k = 2 there is none for any N (false neighbours).
- L3 confirmed and sharper. In random order the rise ends at step k exactly and is 0 afterwards (at most 0.06 for N >= 10^4, at most 0.02 for N = 10^5). At K = 10 both rise over the first k steps, but only the map from step k on: 0.36 and 0.19 against 0.00 at k = 3, N = 10^5, with a spread of 0.01 over the orbits. So L3 is too strong where it says that the method alone does not separate the two at K = 10. What remains true is that no exponent can be read there.
- A slope above 0 from step k on shows that neighbours stay related, that is, the order of the samples matters. It is not by itself evidence of chaos: correlated noise was not tested.
- For study p4: the rule for the range can start at step (k-1) tau + 1, and the same samples in random order are a control of the same length and distribution.

(c) Run time at N = 10^4, n = 20, best of 3, 1 and 4 tasks: 0.11 and 0.03 s at k = 1, 0.17 and 0.05 s at k = 3, 0.33 and 0.08 s at k = 5.

## Independent review

A fresh Sonnet reviewer read the spec, the code, the tests and the text of the source, not the notes. No CRITICAL or HIGH finding, and none in `rosenstein_curve`.

| # | Severity | Finding | Disposition |
|---|----------|---------|-------------|
| 1 | MEDIUM | `curve_slope` on an integer curve wraps without an error (Int8 -128, 127: -1 instead of 255) | fixed, D143a |
| 2 | MEDIUM | `curve_slope` on a binary16 curve of 100 steps gives NaN instead of 1 | fixed, D143a |
| 3 | LOW | the docstring does not say that integers above 2^53 are rounded | fixed |
| 4 | LOW | views, offset-indexed input, unchanged input and narrow curves without a test | tests added, D143a, D143b |

Neither MEDIUM finding can occur on the output of `rosenstein_curve`, which is in binary64 or wider. The fix was checked by the tests and by both comparisons, not by a second review.

The reviewer also noted, not as a finding: two candidates closer than about 1e-154 of the largest sample both have a computed distance of 0, and the smaller index is taken. This is the rule of D141 for equal computed distances.

`verify/lyap-wolf.jl` now runs its main part only when called directly, because `verify/lyap-rosenstein.jl` includes it for the series. Its comparison was repeated: 128 cases pass, as before.

## Not checked

- Series longer than 10^4 against the oracle, or a delay above 1 (the tests have tau = 2 on 300 samples).
- The Lorenz and Rossler rows of the tables and the noise tests of the source (Tables IV to VII).
- Correlated noise as a control.
- The printed article: the tables are those of the manuscript.
