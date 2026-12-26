# Verification: lyap-eckmann-ruelle

Spec: `../../01-spec/output/lyap-eckmann-ruelle-spec.md` (criteria 1 to 16, criterion 17, Amendments D145 and D163). Package tests: `test/lyap-eckmann-ruelle/runtests.jl`, 208 of 208 pass with bounds checks on. Oracle: `verify/lyap-eckmann-ruelle.jl` writes series and results, `verify/lyap-eckmann-ruelle-oracle.py` (SciPy k-d tree and pivoted QR, written from the spec) recomputes them. Raw output: `lyap-eckmann-ruelle-verify-log.txt`. CPU only, so there are no [local] GPU criteria.

**Status: every criterion of the amended spec is met and no CRITICAL or HIGH finding is open; accepted by the owner on 2026-12-26.** No error was found in the results of the code. Criterion 14 was not met as first written, because its tolerance is beyond binary64 for some series; it was changed after the results were known (D163).

## Evidence

"T" = package test, "V" = verify scripts.

| Criterion | By | Evidence | Verdict |
|-----------|----|----------|---------|
| 1 exact linear recursion | T | within 1e-9 of the recursion on the exact matrix | PASS |
| 2 geometric series | T | ln 2 and -ln 2 within 1e-14; ranks 1, exponents and sums within 1e-12 | PASS |
| 3 cases by hand | T | radii, ranks, counts equal, residuals and exponents within 1e-13; the sets U_a and the slopes are tested only through these | PASS |
| 4 direct evaluation | T | 12 cases, 256-bit: radii equal, residuals and exponents within 1e-9; I1 and I2 hold | PASS |
| 5 logistic recursion | T | d = 1 within 0.005 of ln 2; d = 2 within 0.015 of ln 2 and 2 ln 2 | PASS |
| 6 Henon recursion | T | within the limits of the spec for d = 2 and 3 | PASS |
| 7 regular orbits | T | largest exponent at most 0.002 for d = 2, 3, 4 | PASS |
| 8 noise | T | largest exponent above 1, residual above 0.5 standard deviations, at q = d + 4 only (finding 1) | PASS |
| 9 rounded data | T | a count below K, first exponent within 0.02 of ln 2 | PASS |
| 10 scaling | T | factors 2^-300 to 2^300 bit for bit | PASS |
| 11 input errors | T | 36 assertions | PASS |
| 12 threads | T, V | 1 and 4 tasks equal; two processes with 1 and 5 threads, 370 files equal byte for byte | PASS |
| 13 element types | T | double-double and arbitrary precision within 1e-20; binary32 equals binary64 | PASS |
| 14 independent oracle | V | 360 cases. Radii identical in all. Full rank, nothing left out: ranks and counts identical in 300 of 300, exponents within 1e-6 in 274 of 300. The other 26 meet the second part of D163. Details below | PASS as amended (not met as first written) |
| 15 Figure 2 of Eckmann1986 | V | d = 5: 1.474 against the variational 1.499 per unit time, second exponent 0.031; figure below | PASS |
| 16 short series, noise, time | V | tables below; report only | reported |
| 17 extreme ranges, rank limit (D163) | T | 6 assertions | PASS |

The two defects repaired at stage 03 were checked with the verify script: slope above 1e154, relative agreement with the exact value to the last digit printed, count 4; residuals near 1e-200 within 2.2e-16 of arbitrary precision.

## Criterion 14

**Full rank, nothing left out (300 cases).** 26 cases differ by more than 1e-6, at most 2.7e-4: 24 on regular orbits at d = 4 and 5, 2 on the logistic recursion at d = 3. In all 300 the largest exponent agrees within 2.4e-8.

The cause is rounding, not the method or the code. The 26 cases were evaluated again in 80-digit arithmetic, with normal equations and a Gram-Schmidt recursion instead of QR:

| Against the 80-digit value | Largest deviation |
|---|---|
| library in double-double | 0 (all 26 cases equal after rounding to binary64) |
| library in binary64 | 4.2e-4 |
| oracle in binary64 | 4.1e-4 |
| first exponent, library in binary64 | 3.3e-8 |

Both binary64 programs are equally far from the exact value. On a regular orbit the points lie on a smooth curve, so for d = 4 and 5 the fits have full rank but are nearly singular, and the smallest exponent loses digits. The 1e-6 of the criterion cannot be reached there in binary64.

**A rank below d or an entry left out (60 cases).** Limits set before the first comparison: ranks and counts different in at most 1 of 1000 references, exponents within 0.01. Ranks and counts are within the limit in all 60; the exponents are not in 6 (at most 0.033; rounded data at d = 2 and 3, logistic at d = 4). The largest exponent agrees within 2.2e-4 in all 60. All 6, and one more, were evaluated in double-double too, and the library itself then moves by up to 0.047. On rounded data only the later exponents move, by up to 0.046; the first stays within 2e-5. On the logistic recursion at d = 4, q = 20 all four move, the first from 2.734 to 2.781, because 214 fits lose rank in binary64 and none in double-double. So these exponents are not determined better than a few 0.01 in binary64, and both programs share that error where they agree.

The oracle was checked with ten deliberate changes to a copy of one case (a count, a rank, a radius by one unit in the last place, two exponents by 2e-6, a short file, another window, number of neighbours and series, a false error): it reports all ten. Its first version missed the count and the rank, because a wrong count moved the case into the group with the wider limits; the group is now decided by the oracle alone. This did not change the numbers above.

## Lorenz equations (criterion 15)

![Exponents over matrix dimension](lyap-eckmann-ruelle-lorenz.png)

Orange: variational exponent and 0. From d = 5 on the first exponent is 1.45 to 1.47 and the second 0.02 to 0.03. At d = 3 the first is 2.2, at d = 2 it is 12.8. The negative exponents depend on d, except one near -26.

## Short series (criterion 16a)

Error in % of the exponent (ln 2; tangent exponent for Henon): mean / worst / segments within 10%, 20 segments of one orbit, w = 9. Other estimators: k = 2, ball 0.05 R for Wolf and Kantz.

| Series, N | Eckmann-Ruelle, d = dimension | Eckmann-Ruelle, d one larger, largest | Wolf | Rosenstein | Kantz |
|---|---|---|---|---|---|
| logistic 100 | 0.7 / -7.7 / 20 | 106 / 119 / 0 | 0.4 / -8.1 / 20 | 0.3 / 7.7 / 20 | 1.2 / 7.2 / 20 |
| logistic 200 | 0.5 / -4.6 / 20 | 106 / 111 / 0 | 0.1 / -6.3 / 20 | 0.3 / 3.2 / 20 | 3.4 / 10.5 / 19 |
| logistic 500 | 0.2 / 1.4 / 20 | 102 / 106 / 0 | -0.6 / 3.5 / 20 | -0.3 / -2.1 / 20 | 3.9 / 8.7 / 20 |
| Henon 100 | -5.9 / -30.6 / 12 | 78 / 101 / 0 | -2.3 / -27.6 / 10 | -10.4 / -31.5 / 9 | -0.2 / -14.8 / 18 |
| Henon 200 | -2.3 / -13.2 / 18 | 95 / 117 / 0 | -2.1 / -13.8 / 16 | -8.1 / -23.7 / 13 | 2.0 / 8.9 / 20 |
| Henon 500 | -0.1 / -5.6 / 20 | 90 / 102 / 0 | 0.0 / 7.4 / 20 | -4.6 / -9.5 / 20 | 2.3 / 5.4 / 20 |

With d equal to the dimension of the system the method is as good as the others. With d one larger, the largest output is about twice the exponent (L1), for every segment.

## Standard map (criterion 16b)

Observable sin x + 0.6 cos x, w = 9, q = d + 4, median of 4 chaotic orbits. "Res" is the median residual over the standard deviation. Random order: samples of the first orbit. d = 1 and N = 10^3 are in the log.

| K | N | d | exponents | res | random order | res |
|---|---|---|---|---|---|---|
| 2 (tangent 0.39 to 0.46) | 10^4 | 2 | 2.62 -0.11 | 0.72 | 3.07 -0.07 | 1.0 |
| 2 | 10^4 | 3 | 0.92 0.20 -0.71 | 0.007 | 1.80 0.39 -0.50 | 0.92 |
| 2 | 10^4 | 4 | 0.70 0.37 -0.35 -0.87 | 0.003 | 1.21 0.41 -0.03 -0.61 | 0.83 |
| 2 | 10^4 | 5 | 0.81 0.43 0.00 -0.43 -0.94 | 0.002 | 0.87 0.36 0.09 -0.18 -0.66 | 0.76 |
| 2 (0.43 to 0.46) | 3x10^4 | 4 | 0.71 0.41 -0.40 -0.89 | 0.0008 | 1.49 0.46 -0.02 -0.61 | 0.84 |
| 10 (1.63) | 10^4 | 3 | 1.77 0.37 -1.14 | 0.32 | 1.83 0.39 -0.53 | 0.92 |
| 10 | 10^4 | 5 | 1.11 0.49 0.07 -0.32 -1.00 | 0.54 | 0.89 0.37 0.09 -0.16 -0.66 | 0.76 |
| 10 (1.62 to 1.63) | 3x10^4 | 3 | 1.92 0.49 -1.40 | 0.12 | 2.19 0.43 -0.52 | 0.93 |
| 10 | 3x10^4 | 5 | 1.43 0.70 0.11 -0.45 -1.29 | 0.40 | 1.08 0.42 0.11 -0.17 -0.65 | 0.77 |

- L4 and L5 confirmed. At K = 2 the value near the true one is the second output at d = 4 and 5, never the largest. At K = 10 no d is reliable up to N = 3x10^4.
- The exponents of a random order can be close to those of the map (K = 10, d = 3: 1.83 against 1.77). The residual separates them: 0.92 against 0.32.

## Noise and run time (criteria 16c and 16d)

s' = phi s + noise, N = 10^4, w = 9, q = d + 4, first exponent for d = 1 to 5: phi = 0.9: 5.35, 2.06, 1.13, 0.77, 0.58, residual 0.44 to 0.30; phi = 0.99: 4.08, 1.51, 0.85, 0.59, 0.46, residual 0.12 to 0.08. The residual of strongly correlated noise is therefore small, and a control series with the same correlations is needed (L3).

Run time at N = 10^4, q = d + 4, with 1 and 4 tasks: d = 1, 0.22 and 0.09 s; d = 3, 0.49 and 0.16 s; d = 5, 0.76 and 0.23 s.

## Independent review

A fresh Sonnet reviewer read the spec, the code and the tests, not the notes, and compared 600 random cases with its own 60-digit brute force: radii and ranks identical; in the 521 cases without an entry near 0, counts equal and exponents within 1.1e-14. No CRITICAL finding, and none on the results of the code. Findings 1 to 3 were confirmed by our own runs (end of the log).

| # | Severity | Finding | Disposition |
|---|----------|---------|-------------|
| 1 | HIGH | L3 and the docstring say that noise gives large positive exponents. True only for few neighbours: uniform noise at d = 2 gives 2.49 for q = 7, 0.73 for q = 50, -0.08 for q = 200, -0.56 for q = 1000; phi = 0.99 gives -0.01 for q = 100. The absence of a positive exponent is no evidence against noise | fixed: L3 and docstring, D163 |
| 2 | HIGH | I3 says that adding a constant leaves the results unchanged up to rounding. False for rounded data: distances equal in decimal differ in the last bit, so ties, and with them the balls, change. Logistic, N = 2000, d = 2, one digit: 0.544, -0.959; after adding 1: 0.392, -0.493. Full precision is not affected | fixed: I3 and docstring, with the advice to pass rounded data as integers, D163 |
| 3 | MEDIUM | The suite passes with a changed rank tolerance (d eps or 1e4 eps), with a plain sum, and without the check for a result above the largest number. We add: also with either defect of stage 03 put back | fixed except the plain sum: "AC17", D163 |
| 4 | MEDIUM | L3, L4 and L7 do not state all settings, so some numbers are not reproduced: L7 Henon at N = 100 is 5.9% low, 31% at worst, against 3% and 22%; L4 at K = 10, d = 5 gives 1.11 against 1.02 | fixed: D163 refers to the tables above |
| 5 | LOW | A sample difference near 1e-310 beside 1 raises "a distance is larger than the largest Float64" | left: outside the range in the docstring, and an error, not a wrong value |
| 6 | LOW | The limit of -34 / tau of D145 holds for few neighbours; with 1000 it is about -29 | fixed: D163 |
| 7 | LOW | tau >= N at d = 1 gives an unclear message | left: it is an input error as the spec asks |

## Corrections (Amendment D163)

Approved by the owner on 2026-12-26 after this report was first presented.

- Spec: I3, L3, the numbers of L3, L4 and L7, the limit of D145, criterion 14, new criterion 17. The new text of criterion 14 was written after the results were known.
- Docstring: findings 1 and 2. No line of code changed; the 360 cases exported again are equal byte for byte.
- Tests: "AC17", 6 assertions. The table shows whether the suite reports a change of the code.

| Change | Before D163 | After |
|---|---|---|
| rank tolerance d eps | no | yes |
| rank tolerance 1e4 eps | no | yes |
| no check for a result above the largest number | no | yes |
| norm as root of a sum of squares (defect of stage 03) | no | yes |
| residual as root of a sum of squares (defect of stage 03) | no | yes |
| plain sum instead of the compensated sum | no | no |

The last one stays open as a known gap: with a plain sum every result is still within the limits of the suite.

## Not checked

- Series longer than 10^4 against the oracle.
- The double-double runs of the second group, the runs for findings 1 to 3 and the changed copies of the code come from throwaway scripts; only their output is kept, in the log.
- The other package suites, Aqua and JET were not rerun; stage 03 ran them.
- Noise added to a chaotic series.
- The Appendix of Eckmann1986 was not used (see the spec).
