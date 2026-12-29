# Verification: forced-pendulum

Spec: `../../01-spec/output/forced-pendulum-spec.md` (D167, criteria 1 to 18; criterion 19, D169). Package tests: `test/forced-pendulum/`, 374 of 374 pass with bounds checks on. Scripts: `verify/forced-pendulum.jl` and `verify/forced-pendulum-oracle.py` (SciPy 1.18.1, own right-hand side, written from the equations). Raw output: `forced-pendulum-verify-log.txt`, one run of every group on the final code, 2026-12-29.

**Status: every criterion is met, no CRITICAL or HIGH finding is open. Accepted by the owner on 2026-12-29 (D169).** With it the owner accepted one change of the interface: the period map refuses a section phase beyond one turn (criterion 19).

## Evidence

"T" = package test, "V" = verify scripts. S12 is the order-8 table (`KahanLi`).

| Criterion | By | Evidence (bound) | Verdict |
|-----------|----|------------------|---------|
| 1 gradient, Hessian, corrector pair | T, V | second seed, 1000 points: 10.5 eps in binary64, 0.2 eps in double-double (16) | PASS |
| 2 partial flows | T, V | second seed: 0.86 eps and 0.014 eps (16) | PASS |
| 3 orders, Taylor reference | V | leapfrog 2.00; Forest-Ruth 4.00 to 4.01; PEFRL and SABAC2 4.00; Yoshida 5.98 to 6.01 (within 0.15); `forced-pendulum-order.png` | PASS |
| 4 energy, 1000 periods | T, V | PEFRL 7.1e-8 (1e-6), S12 4.2e-12 (1e-10); over 4000 periods PEFRL stays at 7.1e-8, S12 reaches 5.2e-12 | PASS |
| 5 symmetry and reversor | T, V | S bitwise; P R P = R to 8.6e-12 (1e-10) | PASS |
| 6 period map, Taylor reference | V | S12 with 40 steps 8.7e-15 (1e-12); orders 2.00 and 4.00 (within 0.1) | PASS |
| 7 Jacobian | T, V | determinant 14.7 eps regular, 15.4 eps chaotic (64); against the variational equations in SciPy 2.4e-14 relative; differences and zero entries by test | PASS |
| 8 phase at the end of a period | T, V | at most 532 eps, S12 with N = 400 (28 800); PEFRL with N = 100: 92 eps (2000) | PASS |
| 9 exact orbits, saddle rate | T, V | q = p = 0 kept exactly; rate at eps = 0 to 3.3e-15 (1e-12); equal to SciPy to 1.5e-14; Equation 11 within 1.4e-3 eps^4 (5e-3) | PASS |
| 10 centre and resonance | T, V | trace to 8.1e-15 (1e-12); edges within 0.032 eps^2 (0.1) | PASS |
| 11 splitting | T, V | residual at most 1.2e-3 A (0.02); falls by 100 (80 to 120); integral of Equation 13 by quadrature equal to -A/eps to 9e-16 | PASS |
| 12 leapfrog rate | T, V | 1.1e-14 (1e-11) | PASS |
| 13 no forcing | T, V | I constant bitwise, pendulum F4 within B(n) by test; Equation 14 against the elliptic integral 1.05e-5 (1e-3) | PASS |
| 14 starts | T, V | 2.6 eps in binary64, 0.2 eps in double-double (8) | PASS |
| 15 layer width, 10^5 periods | T, V | between 0.85 and 2.5 times omega A (1/3 to 3); the largest is w at q = pi for omega = 3, eps = 0.1 | PASS |
| 16 bound of I | T, V | at most 0.83 of the bound of Equation 9 | PASS |
| 17 second code | V | SciPy DOP853, 100 periods: 7.3e-14, 1.5e-13, 1.9e-11 (1e-8). Taylor reference, 20 periods: at most 1.7e-12 | PASS |
| 18 allocation, input, threads | T, V | no allocation; argument errors; states, frames and results equal bit for bit with 1, 2 and 4 threads (period map in binary64 and double-double, flow in binary64) | PASS |
| 19 phase, step, element types, one orbit (D169) | T | three testsets of `fp_stage04.jl` | PASS |

`forced-pendulum-section.png`: period map at omega = 3 with the stochastic layer (red) for eps = 0.1 and 0.2.

## GPU (spec, "Compute")

RTX 5060 Laptop GPU, binary64, PEFRL, 100 steps per period.

| Check | Result (bound) |
|-------|----------------|
| 10^5 regular orbits, 4 periods, states against the CPU | 1.9e-4 of B(n) (1) |
| 4096 orbits in the layer (omega = 3, eps = 0.5), 1000 periods, mean exponent per period | 0.390 on the GPU, 0.392 on the CPU (difference at most 0.0059, four standard errors) |
| Sum of the two exponents on the device | 6.1e-16 (1e-10) |
| Time of the layer run | 5.6 s, against 34.8 s with 4 CPU threads while another job was running |
| Double-double | does not compile for the device; the run falls back to the CPU and says so |

## Independent review

A second agent (Sonnet) got the spec and the code, not the notes. It derived Equations 1 to 9, 11 and 13 again and found them correct, and found that the code agrees with them term by term. No CRITICAL or HIGH finding.

| Severity | Finding | Fix |
|----------|---------|-----|
| MEDIUM | for methods that start and end with a kick (leapfrog KDK, SBAB2) `forward` and `tangent_forward` of the period map differed in the last bits, against the contract of `tangent_forward`; on a chaotic orbit the two paths separate | `forward` and `inverse` take one step at a time; tested with six methods |
| MEDIUM | a large section phase loses digits without an error: at 1e17 the map gave q = 6.20 with one turn back, the reduced phase gives q = 0.084; a phase that overflows the element type gave a state of NaN | a phase beyond one turn, or not finite in the element type, is an argument error |
| LOW | a state of another element type was converted in one path and failed or lost precision in another | method error |
| LOW | `energy_start` ignored the element type of the flow | included |
| LOW | extreme omega gives a step of 0 or infinity, so an identity map or NaN | argument error |
| LOW | no separation rule, so the two-trajectory estimators fail with a dimension error; `propagate_shadow_orbit` accepts a direction of length 4 and returns a wrong value | stated in the documentation of `PeriodMap`; not implemented, because no study asks for it |
| LOW | `inverse` of a table that is not palindromic allocates (the adjoint table is built in each call), and so does the tangent of a Gauss method | none; stated in the notes |

After the fixes all 34 suites of the package pass, with Aqua, JET and layering: 1 453 476 pass, 0 fail, 12 broken, all known before.

## Not verified

- Equations 10, 12, 14, 15 and 16 were not derived a second time; 10, 12 and 14 are checked by numbers above, 15 is an estimate checked to a factor 3, 16 is not used by the code.
- The Taylor reference over 100 periods was not run for all three orbits; it takes several minutes per orbit.
- The two-trajectory estimators on this map: not supported.

## Open

- Inconsistency 3 of the spec stays open: `_config/research-question.md` (R2) does not define J.

## Audit

| Check | Result |
|-------|--------|
| Evidence | pass: 19 of 19 criteria have a number, a test or a plot |
| Review closed | pass: no open CRITICAL or HIGH finding |
