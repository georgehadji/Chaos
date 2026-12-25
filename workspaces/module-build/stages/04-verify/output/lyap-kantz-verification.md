# Verification: lyap-kantz

Spec: `../../01-spec/output/lyap-kantz-spec.md` (criteria 1 to 14, Amendment D144). Package tests: `test/lyap-kantz/runtests.jl`, 324 of 324 pass with bounds checks on. Oracle: `verify/lyap-kantz.jl` writes series and curves, `verify/lyap-kantz-oracle.py` (SciPy k-d tree, written from the spec) recomputes them. Raw output: `lyap-kantz-verify-log.txt`. Only a docstring of the library changed after the stage 04 runs. CPU only, so there are no [local] GPU criteria.

## Evidence

"T" = package test, "V" = verify scripts.

| Criterion | By | Evidence | Verdict |
|-----------|----|----------|---------|
| 1 geometric series | T | ln 2 and -ln 2 within 32 eps | PASS |
| 2 case by hand | T | numbers of neighbours, counts and curve equal the hand-derived ones | PASS |
| 3 direct evaluation | T | 24 cases, 256-bit; I1 to I3 hold | PASS |
| 4 logistic recursion | T | within 0.01 of ln 2 for k = 1, 2, 3 | PASS |
| 5 Henon recursion | T | within 4% of the tangent exponent for k = 2, 3 | PASS |
| 6 regular orbits | T, V | at most 1e-4 (T); at most 1.7e-5 for k = 2, 3, 5, tau = 1, eps = 0.01 R (V) | PASS |
| 7 noise | T | first step at least 2.5, slope over 1 to 14 at most 0.01 | PASS |
| 8 scaling | T | factors 2^-600 to 2^1023: same numbers of neighbours and counts | PASS |
| 9 input errors | T | 44 assertions | PASS |
| 10 threads | T, V | task counts 1, 3, 4, 3000 equal; two processes with 1 and 4 threads, 317 files equal byte for byte | PASS |
| 11 element types | T | binary64, double-double, arbitrary precision; binary32 equals binary64 | PASS |
| 12 independent oracle | V | 320 cases (8 series, k = 1, 2, 3, 5 with tau = 1 and k = 3 with tau = 2, two ball sizes, w = 0, 9, c_min = 1, 5): same numbers of neighbours and counts, no pair at the edge of the ball; curves within 1.8e-15, slopes within 1.3e-15; 12 cases without a reference vector are errors in both | PASS |
| 13 program of the source | - | dropped by the owner on 2026-12-25 (K8): the program was not downloaded or read | DROPPED |
| 14 short series, local slopes, time | V | figure and tables below; report only | reported |

The oracle was checked with ten deliberate changes to a copy of the library files (a number of neighbours, a count, the curve and the slope by 2e-10, a shifted and a short curve, another range, window and ball size, a false error): it reports all ten.

With tau = 2 (outside criterion 6) the regular orbit at K = 2 gives a slope of -0.003 at eps = 0.03 R and -0.0009 at 0.01 R, and 440 to 820 neighbours instead of about 55 to 170: that delay does not separate the points of this orbit. The sign is negative, so it is no false chaos, but the zero of a regular orbit depends on the embedding.

## Short series (criterion 14a)

Error in % of the exponent (ln 2; tangent exponent for Henon): mean / worst / segments within 10%, 20 segments of one orbit, k = 2, w = 9. Kantz: steps 0 to 3 (logistic) and 0 to 5 (Henon). Rosenstein: steps 0 to 3 and 0 to 6, as in its own report.

| System | N | Rosenstein | 0.1 R, c_min 1 | 0.05 R, c_min 1 | 0.02 R, c_min 1 | 0.02 R, c_min 5 |
|---|---|---|---|---|---|---|
| logistic | 100 | 0.3 / 7.7 / 20 | -3.2 / -9.9 / 20 | 1.2 / 7.2 / 20 | 4.3 / 17.5 / 17 | 34.0 / 84.0 / 4 of 16 |
| logistic | 200 | 0.3 / 3.2 / 20 | -1.0 / 7.3 / 20 | 3.4 / 10.5 / 19 | 3.4 / 7.5 / 20 | 30.0 / 57.8 / 0 |
| logistic | 500 | -0.3 / -2.1 / 20 | -0.8 / 7.1 / 20 | 3.9 / 8.7 / 20 | 3.0 / 6.2 / 20 | 5.7 / 10.3 / 19 |
| Henon | 100 | -10.4 / -31.5 / 9 | -14.6 / -20.8 / 3 | -0.2 / -14.8 / 18 | 2.1 / -24.3 / 15 | 39.0 / 46.5 / 0 of 5 |
| Henon | 200 | -8.1 / -23.7 / 13 | -14.9 / -19.7 / 0 | 2.0 / 8.9 / 20 | 1.2 / 14.2 / 18 | 19.4 / 32.9 / 4 |
| Henon | 500 | -4.6 / -9.5 / 20 | -15.0 / -18.3 / 0 | 2.3 / 5.4 / 20 | 3.1 / 8.4 / 20 | 7.6 / 14.4 / 15 |

- L5 and L7 confirmed: a larger c_min biases the slope upwards when the ball is small.
- Neither method is better throughout: Rosenstein on the logistic recursion, a ball of 0.05 R on Henon. The ranges differ and were chosen with the exponent known, so this is not a ranking.

## Local slopes on the standard map (criterion 14b)

![Local slope over tangent exponent](lyap-kantz-finite-n.png)

Observable sin x + 0.6 cos x, w = 9, c_min = 1, S(i+1) - S(i) divided by the tangent exponent of the same samples, median of 4 chaotic orbits. "Share" is the part of the vectors with a neighbour. Random order: samples of the first orbit.

| K | k | N, eps | steps 0 to 7 | share | random order, steps 0 to 7 | share |
|---|---|---|---|---|---|---|
| 2 | 3 | 10^4, 0.01 R | 2.57 0.60 0.84 0.83 0.93 0.61 0.64 0.33 | 0.54 | 9.71 0.10 0.05 -0.07 -0.04 0.07 -0.02 -0.12 | 0.17 |
| 2 | 3 | 10^5, 0.01 R | 2.17 0.78 0.93 1.03 1.01 0.73 0.69 0.43 | 0.97 | 9.77 0.02 0.03 0.00 0.01 -0.02 0.02 -0.03 | 0.66 |
| 2 | 5 | 10^5, 0.003 R | 1.66 0.62 1.01 0.97 0.95 0.80 0.93 0.81 | 0.19 | meaningless | 0.00 |
| 10 | 3 | 10^4, 0.01 R | 1.45 0.76 0.36 0.11 0.03 0.03 0.01 0.00 | 0.33 | 2.67 -0.02 0.05 -0.09 0.04 0.03 -0.02 0.03 | 0.17 |
| 10 | 3 | 10^5, 0.003 R | 1.36 0.90 0.69 0.29 0.15 0.06 0.02 0.01 | 0.29 | 3.37 0.04 -0.02 0.00 0.00 0.01 0.02 0.01 | 0.08 |
| 10 | 5 | 10^5, 0.003 R | 1.28 0.99 0.72 0.33 0.17 0.06 0.03 0.01 | 0.03 | no vector with a neighbour | 0 |

- L2 confirmed: at K = 2, k = 3 the slope lies within 12% of the exponent at steps 2 to 4 for N = 10^5. At k = 2 there is no such part for any N or ball size (false neighbours), as with Rosenstein.
- L3 confirmed: K = 10 has no constant slope up to N = 10^5. The value at k = 5, step 1 (0.99) is one step of a falling sequence, not an exponent.
- L4 confirmed: at k = 5, random order leaves almost no vector with a neighbour, and its curve is then meaningless. As a control it needs a ball size for which its own counts are large.
- For samples in random order the rise ends after step 0 wherever enough vectors have a neighbour. For correlated noise it does not: review finding 1.

(c) Run time at N = 10^4, n = 20, 1 and 6 tasks, best of 3: 0.18 and 0.04 s at k = 1, eps = 0.03 R; 0.10 and 0.02 s at k = 5, eps = 0.01 R.

## Independent review

A fresh Sonnet reviewer read the spec, the code, the tests and the text of the source, not the notes. No CRITICAL finding, and none on the results of the code.

| # | Severity | Finding | Disposition |
|---|----------|---------|-------------|
| 1 | HIGH | Spec, L1: a rise after the first step was said to end "for every series". Correlated linear noise keeps rising, so p4 could take noise for chaos | confirmed by our own run (phi = 0.9 and 0.99); L1 and the docstring corrected, D144 |
| 2 | LOW | Spec, L6: the inequality bounds the curve, not the slope | wording corrected, D144 |
| 3 | LOW | Spec, L4: 309 references not reproduced (264; 270 to 398 for other starts) | rounding decides a chaotic orbit at K = 10; wording corrected, D144 |
| 4 | LOW | n = M - 1 passes the check of n and is then rejected by the check of the window | left: it is an input error as the spec asks, and the message names L = 1 |

The correction of L1 bears on `lyap-rosenstein` too. Its report already says that a rise after step k is not evidence of chaos and that correlated noise was not tested; its spec is not changed here.

At stage 03 another reviewer compared 532 random cases with a 3000-bit brute force without a difference (see the implementation notes).

## Not checked

- Series longer than 10^4 against the oracle.
- Kantz1994: not read (K1), so neither its analysis of fluctuations nor its numbers.
- Noise added to a chaotic series, and correlated noise beyond the two cases of finding 1.
