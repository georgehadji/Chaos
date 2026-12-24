# Verification: lyap-wolf

Spec: `../../01-spec/output/lyap-wolf-spec.md` (criteria 1 to 14, Amendment D142). Package tests: `test/lyap-wolf/runtests.jl`, 277 of 277 pass with bounds checks on. Oracle: `verify/lyap-wolf.jl` writes series and step records, `verify/lyap-wolf-oracle.py` (NumPy, written from the spec) recomputes every step. Raw output: `lyap-wolf-verify-log.txt`. All numbers are from the code after the review fixes. CPU only, so there are no [local] GPU criteria.

## Evidence

"T" = package test, "V" = verify scripts.

| Criterion | By | Evidence | Verdict |
|-----------|----|----------|---------|
| 1 geometric series | T | ln 2 and -ln 2 within 4 eps, all candidates accepted and none accepted | PASS |
| 2 case by hand | T | six steps equal the hand-derived records | PASS |
| 3 direct evaluation | T | 18 cases, 256-bit; I1 to I3 hold | PASS |
| 4 logistic recursion | T, V | within 0.005 of ln 2 (T, k = 1); 0.6853 at k = 2, E = 1 (V) | PASS |
| 5 Henon recursion | T | within 5% of the tangent exponent | PASS |
| 6 regular orbits | T | 18 cases, at most 0.001 | PASS |
| 7 noise | T | at least 1 | PASS |
| 8 scaling | T | factors 2^-600 to 2^600: identical steps | PASS |
| 9 input errors | T | 40 assertions | PASS |
| 10 threads | T, V | four concurrent calls equal; two processes with 1 and 4 threads, 185 files equal byte for byte | PASS |
| 11 element types | T | Float64, Double64, BigFloat within 4 eps; Float32 equals Float64 | PASS |
| 12 independent oracle | V | 128 cases (8 series, k = 1, 2, 3, 5, E = 1, 4, w = 0, 9), 799 744 steps: no wrong step, growths within 1.1e-16; 52 steps differ where two angles agree within 1e-7 rad, all at k = 2 | PASS |
| 13 program of the source | V | 48 cases: 44 equal at every step, 4 equal up to a near tie (steps 33 to 6910), growths within 1.1e-16 | PASS |
| 14 finite N | V | figure and tables below; report only | reported |
| D142a to D142d | T | 23 assertions | PASS |

- Criterion 12 allows the comparison to end at a near tie. The oracle does more: it recomputes each step from the pair the library had before, so all steps are compared. Its angle formula differs from the library's and is accurate near 0.
- Criterion 13 uses the listing of Wolf1985, Appendix B, typed from the page images and compiled with GNU Fortran 16.2.0 in 64-bit reals. The listing is copyrighted and not in the repository, so this check cannot be repeated from the repository alone. The source stops one usable vector earlier when E = 1 (its end test is IND >= NPT).
- The oracle was checked on a copy with six deliberate changes (a growth by 1e-9, two partners, a branch, the early flag, the exponent by 1e-9). The first version missed the changed branch; it was corrected, all six are now reported, and both comparisons were repeated.

## Finite N (criterion 14)

![Estimate over tangent exponent](lyap-wolf-finite-n.png)

(a) Henon recursion, 20 segments of 128 samples, k = 2, E = 1, d_max = 0.05 R: 5 of 20 are within the 5% that Wolf1985, Section 8, states for 128 points; the largest error is 36%, the mean -3%. The drafting check (L5 of the spec) had 10 of 20 and 17% on other segments. The source does not give its settings, so this neither confirms nor refutes its statement.

(b) Standard map, observable sin x + 0.6 cos x, w = 9: estimate divided by the tangent exponent of the same samples, median of 4 chaotic orbits. E = 1, d_max = 0.1 / 0.05 / 0.01 R:

| K | k | N = 10^3 | N = 10^4 | N = 3 10^4 |
|---|---|----------|----------|------------|
| 2 | 2 | 2.36 / 2.91 / 3.87 | 2.38 / 3.08 / 4.79 | 2.47 / 3.13 / 5.01 |
| 2 | 3 | 1.16 / 1.24 / 1.32 | 1.18 / 1.20 / 1.19 | 1.18 / 1.14 / 1.17 |
| 2 | 5 | 0.74 / 0.81 / 0.40 | 0.91 / 0.96 / 0.75 | 0.96 / 0.98 / 0.86 |
| 10 | 2 | 0.98 / 1.20 / 1.40 | 1.00 / 1.32 / 1.81 | 1.00 / 1.32 / 1.95 |
| 10 | 3 | 0.54 / 0.66 / 0.65 | 0.81 / 0.87 / 1.01 | 0.85 / 0.95 / 1.03 |
| 10 | 5 | 0.29 / 0.42 / 0.07 | 0.32 / 0.56 / 0.32 | 0.37 / 0.60 / 0.51 |

- L1 to L3 of the spec are confirmed. At E = 4 and K = 10 no setting gives more than 0.66 (N = 3 10^4, full table in the log).
- At k = 2 the vectors have false neighbours (report of `embedding`, F(2) above 0.4), so a value near 1, as at K = 10 and d_max = 0.1 R, is a coincidence of two errors: it moves to 1.95 with a smaller d_max.
- The spread over the 4 orbits is much smaller than the change with k and d_max. Agreement between orbits therefore says nothing about the error of the method.

(c) Run time at N = 10^4, E = 1, one thread, best of 3: 1.5 to 1.9 s at k = 1, 0.6 to 0.7 s at k = 3 and 5.

## Independent review

A fresh Sonnet reviewer read the spec, the code, the tests and the source, not the notes. No CRITICAL or HIGH finding.

| # | Severity | Finding | Disposition |
|---|----------|---------|-------------|
| 1 | MEDIUM | rounding can prefer the farther of two candidates at exactly equal angles (2 of 3484 integer series) | fixed, D142a |
| 2 | MEDIUM | theta never varied in the tests | tests added, D142b |
| 3 | MEDIUM | tie and limit rules without a test | tests added, D142b, D142c |
| 4 | LOW | endless loop for a theta that becomes 0 in Float64 | fixed, D142b |
| 5 | LOW | pi/2 rejected in some element types | fixed, D142b |
| 6 | LOW | squares underflow for series that span more than about 2^511: wrong growths without an error | fixed: such separations count as 0, D142d |
| 7 | LOW | a difference from the listing not stated (ties of the first partner) | added to the spec as D5 |

The reviewer proved that the single pass over distance shells equals A4 and A6 in exact arithmetic, and found the index shifts, the input errors and the citations correct. No finding is open. The fixes were checked by the tests, the deliberate errors of the test plan and both comparisons, not by a second review.

## Not checked

- Series longer than 10^4 against the oracle, or a delay above 1 (the tests have tau = 2 on 300 samples).
- The statement of the source for other systems (Table I).
- Extended precision on long series.
