# Verification: shadow-hamiltonian

Spec: `../../01-spec/output/shadow-hamiltonian-spec.md` (D170; criterion 4 as amended by D171, criteria 7, 16 and 17 by D172). Package tests: `test/shadow-hamiltonian/`, 2720 of 2720 pass. Scripts: `verify/shadow-hamiltonian.jl` and `verify/shadow-hamiltonian-oracle.py` (SymPy 1.14.0, written from the equations). Raw output: `shadow-hamiltonian-verify-log.txt`, one run of every group on the final code.

**Status: every criterion is met, no CRITICAL or HIGH finding is open. Accepted by the owner on 2026-12-29 (D172).** With it the owner accepted a clearer wording of criteria 7 and 16 and the new criterion 17.

## Evidence

"T" = package test, "V" = verify scripts. F7 is the forced pendulum, F4 the pendulum.

| Criterion | By | Evidence (bound) | Verdict |
|-----------|----|------------------|---------|
| 1 leapfrog coefficients | T, V | equal in fractions; 0.22 eps in binary64, 0.002 eps in double-double (4); the second code gives both rows of Equation 7 with exact fractions | PASS |
| 2 corrector coefficients | T, V | 9.1e-37 for the 20 entries (1e-34) | PASS |
| 3 functions and operators | T, V | Equation 5 on F7 is an identity in SymPy; automatic differentiation, second seed: 16.8 eps and 0.15 eps (64) | PASS |
| 4 consistency and order, 51 methods | T, V | largest residue 0.12 of the bound (ABA864, 1.2e-39) | PASS |
| 5 matrix logarithm | T, V | orders 6.00 to 6.01; symplectic Euler 5.00 (within 0.1) | PASS |
| 6 change in one step | T, V | second seed: every order within 0.15 of its value (0.3) | PASS |
| 7 exact flow of the truncated H_h | T, V | at the state of the suite 2.85 to 2.90, 4.99 to 5.07, 6.90 to 6.91 (within 0.2); at a second state see below | PASS |
| 8 long orbits | T, V | 2.00, 4.00, 5.99 to 6.00 for leapfrog; 4.00, 4.00, 5.99 to 6.01 for SABAC2 and Forest-Ruth (within 0.15); `shadow-hamiltonian-order.png` | PASS |
| 9 no drift | T, V | 2000 periods against 200: at most 1.04 (1.5); 20000 periods against 200: at most 1.06 | PASS |
| 10 gain in the layer | T, V | 121 and 7850 (50, 2000) | PASS |
| 11 invariant part | T, V | the six identities, and the remainders of orders 2 and 4 for any coefficients, are identities in SymPy; beta of SABA2 to 2.2e-78 | PASS |
| 12 conjugate leapfrogs | T, V | traces equal to 1.4e-76 (1e-25) | PASS |
| 13 effective system | T, V | against the Taylor reference: order 4.00 (within 0.1); 0.26 and 0.22 percent not explained at 16 steps (0.5) | PASS |
| 14 pendulum | T, V | orders 4.01 and 3.99 (within 0.1) | PASS |
| 15 rounding | T, V | second seed: at most 0.11 eps, also for SABAC2 and `Pendulum(0.7)` (4) | PASS |
| 16 contracts | T, V | values and steps allocate nothing; 1, 2 and 4 threads bitwise equal; argument errors and non-finite states as stated; stored coefficients are read without allocation | PASS |
| 17 refused tables | T | both cases give an argument error; none of the 51 methods is refused in binary32 or 256 bits | PASS |

Second code, end to end: for 51 methods and 612 method-state pairs on the three flows, h H_1 to h^4 H_4 of the library agree with sums of symbolic Poisson brackets to 4.4e-61. That code uses neither the nine functions nor the table of Equation 5.

Coefficients (g2, g3) of the methods of order 4, reported as criterion 11 asks: Forest-Ruth (-0.0413, -0.0661), PEFRL (-4.27e-4, -6.05e-5), Calvo-Sanz-Serna (-2.71e-4, -7.37e-5), ABA864 (-3.41e-5, -3.41e-5), ABAH864 (-1.30e-4, -1.30e-4), SABAC2 (2.49e-4, 4.72e-4), SBABC2 (5.79e-4, 9.26e-4).

## Device, NVIDIA GeForce RTX 5060 Laptop GPU

| Check | Result (bound) |
|-------|----------------|
| Correction and H_h at 10^5 states, binary64 and binary32, leapfrog and SABAC2, against the CPU | 0.030 of 64 eps max(1, abs(H)) (1) |
| 10^5 regular orbits of the effective system, 4 periods, states against the CPU | 2.4e-4 of B(n) (1) |

## Independent review

A second agent (Sonnet) got the spec and the code, not the notes or the tests. It derived Equations 1, 4, 5, 9, 10 and 11 and Algorithm 1 again and found the code equal to the spec term by term. No CRITICAL or HIGH finding.

| Severity | Finding | Fix |
|----------|---------|-----|
| MEDIUM | `shadow_coefficients` allocates (223 kB for leapfrog) and is computed in every call; criterion 16 says that a coefficient lookup allocates nothing | none in the code: criterion 16 reworded (D172) |
| LOW | weights that do not sum to 1, or empty lists, gave coefficients without an error | argument error; new test |
| LOW | `invariant_part` trusted the declared order: a table of order 1 declared as order 2 gave a beta | a term below the declared order is an argument error; new test, which also shows that no table of the library is refused in binary32 or 256 bits |
| LOW | a large action I costs digits in `energy_deviation`, because H contains omega I | stated in the documentation: start with I = 0 |
| LOW | BigFloat coefficients have the precision that is set at the call, not that of the table | none: the rule of Julia for BigFloat |
| LOW | `Pendulum(1)` with an integer amplitude is refused | none: the message names the types |
| LOW | a corrected method on an effective system gives a method error, not an argument error | none: it is an error, and the documentation states the limit |

The fixes change only `src/Shadow/`, on which no other module depends. After them every suite of the package passes, with Aqua, JET and layering: 1 456 202 pass, 0 fail, 12 broken, all known before.

## Changes of the criteria (D172)

- **Criterion 7.** It asks for the orders "between h = 1/8 and 1/16" and names no state. At a second state two values lie outside 0.2 there: 7.22 for leapfrog (drift, kick, drift) and 7.55 for Forest-Ruth. This is the approach to the limit, not an error: with smaller steps the orders fall to 7.02 and 7.07 between 1/128 and 1/256, and a flow computed 12 times finer gives the same numbers. Accepted wording: at the state of the suite as before; at any other state the order between h = 1/128 and 1/256 is within 0.1.
- **Criterion 16.** Accepted wording: a value, reading the stored coefficients of a `ModifiedHamiltonian`, and a step allocate nothing; computing the coefficients of a method (about 0.1 to 0.2 ms) is done once when the object is built and may allocate.
- **New criterion 17.** Weights that do not each sum to 1, and a table with terms below its declared order, are argument errors.

## Not verified

- Equation 11 for the harmonic oscillator was not derived a second time; criterion 5 checks it by numbers.
- KennedySilvaClark2013 Eq. (4) was not expanded again by the reviewer; the second code reproduces Equation 7 without it.
- No statement on Lyapunov exponents or diffusion was tested with ensembles. The module gives the coefficients; the comparison is study p5.

## Audit

| Check | Result |
|-------|--------|
| Evidence | pass: 17 of 17 criteria have a number, a test or a plot |
| Review closed | pass: no open CRITICAL or HIGH finding |
