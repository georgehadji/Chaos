# Spec: shadow-hamiltonian

Status: approved at the stage 01 checkpoint, 2026-12-29 (D170), with open points P1 to P7 settled as proposed.

Library layer: Shadow (`_config/architecture.md`, "Module map" and "Layering"). Milestone M7 (`_config/build-order.md`, row "M7 P5 (R2)"). "Derived" marks a statement derived while drafting. "Drafting check" marks a throwaway numerical check with a prototype in the session scratchpad: not a source, to be reproduced at stages 02 and 04.

## Scope

- Catalog: `_config/catalogs/integrators.md`, section F2 (modified Hamiltonian; a section without a row ID), for the methods of sections A and B. Use: research line R2 (`_config/research-question.md`), study p5.
- Prerequisites, all `verified`: integrator-catalog (method tables, corrected methods), forced-pendulum (F7, period map), F4 (pendulum).
- In scope: (1) the coefficients of the modified Hamiltonian H_h of any table method or corrected method, through h^4; (2) the value of each correction term and of H_h truncated at a chosen power, at a state; (3) the invariant coefficients of the leading term (Equation 9), which decide whether two methods can differ in transport; (4) the effective system of Equation 10; (5) the modified-energy deviation along an orbit.
- Systems: F7, F4 and the harmonic oscillator.
- Out of scope: Gauss and Tao methods; kinetic parts that are not quadratic; terms beyond h^4, so the leading term of the methods of order 6 and higher; the vector field of H_h (P5); the choice of arms, steps, ensembles and transport measure (transport metrics, study p5).
- Read for this spec: KennedySilvaClark2013, section III, in its open version arXiv:1210.6600; equation numbers are those of that version. LaskarRobutel2001 and Yoshida1990 through integrator-catalog-spec. Not read: Reich1999 and HairerLubichWanner2006, the origin sources of section F2; no equation is quoted from them (P1).

## Equations

Notation. Positions x, momenta y; h the step; H = K(y) + V(x); K quadratic, with constant second derivative matrix M; v = grad K the velocity; g = grad V the gradient; a = M g. D^nV(u1, ..., un) is the n-th derivative of V at x along the directions u1 to un. For F7: x = (q, phi), y = (p, I), v = (p, omega), M = diag(1, 0), a = (V_q, 0).

1. Bracket and operators. {A, B} = A_y . B_x - A_x . B_y, and L_A B = {A, B}: KennedySilvaClark2013, section III.D. Then L_K f = v . f_x and L_V f = -g . f_y; these are the rates of change of f along the drift and along the kick. The commutator of L_A and L_B is L_{A,B}, so the series in commutators becomes a series in functions (KennedySilvaClark2013, section III.B).
2. Modified Hamiltonian. One step is a product of exact partial flows, in the order of application: exp(c_1 h L_K) exp(d_1 h L_V) exp(c_2 h L_K) ... The logarithm of the product, divided by h, is the operator of H_h = K + V + h H_1 + h^2 H_2 + h^3 H_3 + h^4 H_4 + ... : series KennedySilvaClark2013 Eqs. (2), (3); Yoshida1990 Eq. (3.1). A palindromic method has H_1 = H_3 = 0: Yoshida1990 Eq. (3.4).
3. The series is formal. In general it does not converge, and H_h truncated at a power of h is conserved up to the next power only (KennedySilvaClark2013, section III.B, on convergence). The module states no exact conservation law.
4. Basis. For quadratic K, every nested bracket of K and V with at most 5 letters is a combination of these functions (derived):

| Power | Functions |
|-------|-----------|
| h | N1 = DV(v) |
| h^2 | B1 = D^2V(v, v), W = DV(a) |
| h^3 | C1 = D^3V(v, v, v), C2 = D^2V(v, a) |
| h^4 | E1 = D^4V(v, v, v, v), E2 = D^3V(v, v, a), E3 = D^2V(v, M D^2V v), E4 = D^2V(a, a) |

5. Action of the two operators on the basis (derived from Equation 1):

| f | L_K f | L_V f |
|---|-------|-------|
| K | 0 | -N1 |
| V | N1 | 0 |
| N1 | B1 | -W |
| B1 | C1 | -2 C2 |
| W | 2 C2 | 0 |
| C1 | E1 | -3 E2 |
| C2 | E2 + E3 | -E4 |

6. Hence H_1 = n N1, H_2 = b B1 + w W, H_3 = c1 C1 + c2 C2, H_4 = e1 E1 + e2 E2 + e3 E3 + e4 E4, with 9 numbers that depend only on the method table. They come from the logarithm of Equation 2 and the table of Equation 5.
7. Leapfrog, both forms. The first row follows from KennedySilvaClark2013 Eq. (4) with Equation 5; the second row is that equation with K and V exchanged.

| Form | b | w | e1 | e2 | e3 | e4 |
|------|---|---|----|----|----|----|
| drift, kick, drift | -1/24 | 1/12 | 7/5760 | -1/80 | -1/240 | 1/60 |
| kick, drift, kick | 1/12 | -1/24 | -1/720 | 1/120 | 1/60 | -1/240 |

8. Corrected methods. A corrector is a kick with the potential kappa h^3 W; it enters the product of Equation 2 as one more factor. For SABAC_n and SBABC_n kappa = -c/2, with c the coefficient of LaskarRobutel2001 Table II. That c is the number w of Equation 6 for the method without corrector.
9. Invariant part of the leading term (derived). A term of the form {H, G} is a total time derivative along the flow of H, and it is removed by a canonical change of variables near the identity. From Equation 5, with L_H = L_K + L_V:
   - N1 = {H, V}; {H, N1} = B1 - W; {H, B1} = C1 - 2 C2; {H, W} = 2 C2; {H, C1} = E1 - 3 E2; {H, C2} = E2 + E3 - E4.
   - Order 1 and order 3: the leading term is a total derivative. It has no invariant part.
   - Order 2: h^2 (b B1 + w W) is equivalent to h^2 beta W with beta = b + w.
   - Order 4: h^4 H_4 is equivalent to h^4 (g2 E2 + g3 E3) with g2 = 3 e1 + e2 + e4 and g3 = e3 + e4.
   - Both forms of leapfrog have beta = 1/24. They are conjugate, so they have the same Lyapunov exponents, the same rotation numbers and the same areas of invariant regions, although their H_2 differ. Quantities read in fixed coordinates, such as an escape through a fixed value of p, can differ at O(h^2).
10. Effective system of order 2 (derived). A method of order 2 is conjugate, up to O(h^4), to the exact flow of K + V + h^2 beta W. For F7, W = sin^2 q (1 - eps cos phi)^2 (forced-pendulum-spec, Equation 5). The leading effect of the step on every conjugation-invariant quantity is therefore a change of the potential only: an additional harmonic in 2q, and in phi and 2 phi.
11. Closed forms for tests (derived).
    - Harmonic oscillator, any method: H_h is the quadratic form given by the logarithm of the one-step matrix.
    - Leapfrog, F4: the frequency at the centre is 2 asin(h/2)/h = 1 + h^2/24 + O(h^4), the rate at the saddle is 2 asinh(h/2)/h = 1 - h^2/24 + O(h^4). The effective system gives both leading terms.

## Algorithm

1. Coefficients. Expand the product of Equation 2 in words of two non-commuting letters, up to 5 letters, in the arithmetic of the table (exact fractions for rational tables). Take the logarithm by its power series. Map each word of n letters to its right-nested bracket divided by n (Dynkin's form of the series), and evaluate that bracket with the table of Equation 5. This is done once per method.
2. Values. At a state compute v, g, a and the directional derivatives of V in Equation 4, then the sum of Equation 6. For F7 the potential is a sum of three cosines of linear phases, V = -cos q + (eps/2)(cos(q + phi) + cos(q - phi)), and every directional derivative is a closed form. The correction delta H = H_h - H is returned separately from H, so that no digits are lost by subtraction.
3. Truncation is an argument: power 0, 1, 2, 3 or 4. The leading power of a method is the first whose coefficients exceed the accuracy of its table. If the leading power is above 4, the module says so instead of returning zero.
4. Effective system: the flow with the same drift and the potential V + h^2 beta W, whose gradient and Hessian use the corrector pair that each separable flow has. It is an ordinary separable flow: the splitting methods, the tangents, the period map, the estimators and the indicators apply to it.
5. Deviation along an orbit: the largest and the last |H_h(z_n) - H_h(z_0)|, at the ends of complete steps only. Inside a step, or where kicks of consecutive steps are merged, H_h is not defined.
6. Non-finite states give a non-finite value and never an exception. Systems and methods outside the scope raise an argument error.

## Invariants

- I1: the coefficients of K and V in H_h are 1.
- I2: a palindromic method has n = c1 = c2 = 0.
- I3: a method of order p has no term below h^p, up to the accuracy of its table.
- I4: H_h is unchanged under the symmetries of H and under q to q + 2 pi, phi to phi + 2 pi. For a palindromic method it is even in the momenta: (p, phi) to (-p, -phi) for F7.
- I5: delta H does not depend on I, so phi advances exactly by omega h.
- I6: along the orbit of a method, H_h truncated at an even power m changes by O(h^(m + 3)) in one step of a palindromic method, and stays within O(h^(m + 2)) of its first value over long times.
- I7: adding a corrector changes w and the coefficients at h^4, never b.

## Compute

Coefficients: once per method, on the CPU. Values are independent per state, with no memory beyond the state: they are data parallel over orbits, and a GPU candidate through the existing ensemble kernel. CPU and GPU values at the same state agree to 64 eps_T max(1, |H|). Orbits of the effective system use the existing kernels and their agreement rules. No step size, ensemble or threshold is fixed here.

## Oracle

- O1: LaskarRobutel2001 Table II: the 20 published corrector coefficients, for SABA_n and SBAB_n with n = 1 to 10. [all equal w to 5e-37 or better; the table has about 36 digits]
- O2: KennedySilvaClark2013 Eq. (4), evaluated by hand (Equation 7).
- O3: the matrix logarithm of the one-step matrix of the harmonic oscillator, in 256-bit arithmetic.
- O4: the order of the one-step change of H_h, on F7 and F4 with a 256-bit integrator step. It tests all 9 coefficients and all functions together.
- O5: automatic differentiation: nested derivatives of V for Equation 4, and the vector field of truncated H_h for the comparison of its exact flow with one step.
- O6: Equation 11.
- O7: a second code (SymPy) that computes the nested Poisson brackets of K and V for F7 symbolically, for Equations 4 and 5. [all identities hold, and Eq. (4) of O2 gives both rows of Equation 7]

## Acceptance criteria

eps_T is the epsilon of the element type. Values in brackets are drafting checks.

1. Leapfrog: the coefficients equal Equation 7 exactly in rational arithmetic, and to 4 eps_T in binary64 and double-double.
2. O1: |w - c| <= 1e-34 for all 20 entries in 256-bit arithmetic with the tables computed at that precision.
3. Equations 4 and 5 agree with O7 as identities (difference simplifies to 0) and with O5 at 1000 seeded points (omega in 1 to 6, eps in 0 to 1, |q|, |phi|, |p| <= 3) to 64 eps_T times the largest term.
4. I1 to I3 for every table method and corrected method of sections A and B that is built: |coefficient of K or V - 1| and the terms below the declared order are at most 10^(1 - d), d the smaller of the digits of the table and the digits of the arithmetic. [PEFRL: 8.6e-18 at 16 digits]
5. O3: the quadratic form of truncation 4 differs from the matrix logarithm with order 6.0 within 0.1 for palindromic methods, and with order 5.0 within 0.1 for symplectic Euler, between h = 1/8 and 1/16. [6.00 to 6.01; 5.00]
6. O4, one step: the largest change of H_h over 20 seeded states of F7 falls between h = 1/16 and 1/32 with the orders below, within 0.3. For kick-drift-kick leapfrog a single state is not enough, because its h^5 term is small at some states.

| Method | Truncation 0 | 1 | 2 | 3 | 4 |
|--------|---|---|---|---|---|
| symplectic Euler | 2 [2.04] | 3 [2.98] | 4 [4.23] | 5 [4.93] | 6 [5.98] |
| leapfrog, SABA2 | 3 [3.04, 3.02, 2.90] | 3 | 5 [4.97] | 5 | 7 [7.00 to 7.02] |
| Forest-Ruth, SABAC2 | 5 [4.98, 4.88] | 5 | 5 | 5 | 7 [6.93, 7.00] |

7. O5, flow: the exact flow of H_h truncated at 0, 2, 4 over the time h differs from one step with orders 3, 5, 7 for both forms of leapfrog, and 5, 5, 7 for Forest-Ruth and SABAC2, within 0.2, between h = 1/8 and 1/16. [2.87 to 2.90, 4.99 to 5.07, 6.90 to 6.91]
8. Long orbits, F7 at omega = 3, eps = 0.2, 32 and 64 steps per period, 100 periods, regular start (q, phi, p) = (0.5, 0.3, 0): the largest deviation of truncation 0, 2, 4 falls with orders 2, 4, 6 for leapfrog and 4, 4, 6 for SABAC2 and Forest-Ruth, within 0.15. [2.00, 4.00, 6.00; 4.00, 4.00, 6.02; 4.00, 4.00, 6.00]
9. No drift: at 16 steps per period the largest deviation over 2000 periods is at most 1.5 times the one over 200 periods, for truncations 0, 2, 4, on a librating orbit, on an orbit in the stochastic layer (start 1e-3 from the saddle) and on a rotating orbit. [at most 1.44, SABAC2 in the layer; others at most 1.03]
10. Order of the terms in the layer: on the layer orbit of criterion 9 with leapfrog, truncation 2 is at least 50 times and truncation 4 at least 2000 times more accurate than H. [120, 8000]
11. Equation 9: the six identities hold with O7. beta of the two leapfrogs is equal exactly; beta of SABA2 is (2 - sqrt 3)/24; g2 and g3 of SABA2 and SABAC2 are reported, not compared with a source.
12. Conjugation: at F7, omega = 3, eps = 0.2, the traces of the period-map Jacobian on q = p = 0 and on the saddle orbit, with starting phases that differ by omega h/2, are equal for the two leapfrogs to 1e-25 in 256-bit arithmetic. [at most 4e-30 at 30 digits]
13. Effective system: at the same two orbits the trace of leapfrog minus the trace of the effective system falls with order 4.0 within 0.1 from N = 16 to 64 steps per period, and the effective system explains the change of the trace against the exact flow to 0.5 percent at N = 16. [4.00; 0.26 and 0.22 percent]
14. O6: the effective system gives the centre frequency and the saddle rate of F4 with an error of order 4.0 within 0.1 against Equation 11.
15. Rounding: delta H in binary64 at h = 1/4 differs from its 256-bit value by at most 4 eps, at 3000 seeded states with components up to 3. [0.07 eps]
16. A value, a coefficient lookup and a step of the effective system allocate nothing after warm-up. The CPU results are bitwise equal for 1, 2 and 4 threads. A method of order 6 or higher, a Gauss or Tao method, a flow without quadratic K and a truncation outside 0 to 4 raise an argument error or the statement of Algorithm 3. Non-finite states follow Algorithm 6.

## Sources

- KennedySilvaClark2013: section III.B (series for the modified Hamiltonian, convergence), section III.D (bracket), Eqs. (2), (3) (series), Eq. (4) (symmetric product, through 5 letters). Version arXiv:1210.6600.
- Yoshida1990, Eqs. (3.1), (3.4), and LaskarRobutel2001, Eq. (62) and Table II: through integrator-catalog-spec.
- Reich1999, HairerLubichWanner2006: origin of catalog section F2, not read, not used for any number.

## Inconsistencies

1. `_config/architecture.md` (row Shadow) and catalog section F2 plan Symbolics.jl with generated code. Equations 4 to 6 make a symbolic package unnecessary for quadratic K (P2).
2. `_config/research-question.md` (R2) counts it as a falsification when "splittings with different delta H_h give the same diffusion once order and h are controlled". The two leapfrogs have different delta H_h and must give the same diffusion (Equation 9). The clause holds only for methods with different invariant coefficients (P6).
3. The same section asks for an arm with a "processed or modified-kernel scheme". A processed method is conjugate to its kernel, so its processor cannot change transport; only the kernel can. SABAC2 is of order 4 on this system, so it cannot be compared with leapfrog at equal order.
4. The bibliography note of KennedySilvaClark2013 says "not yet read". It applies no longer to section III; the note is changed at stage 05.

## Open points

- P1. Sources. Proposed: KennedySilvaClark2013 (section III, read) and LaskarRobutel2001 for the equations and numbers; Reich1999 and HairerLubichWanner2006 as origin only. Alternative: obtain them first for the statement on exponentially small remainders (needs a download approval).
- P2. No symbolic dependency. Proposed: compute the 9 numbers directly and use closed forms for the 9 functions; change the row Shadow of the architecture and catalog section F2 at stage 05. SymPy stays a test oracle outside the package. Alternative: Symbolics.jl as planned, with a large dependency for the same numbers.
- P3. Highest power h^4. Proposed: as stated. It covers the leading term of orders 1 to 4 and the next term of order 2. Alternative: h^6, with 5th and 6th derivatives, for the leading term of the order-6 methods.
- P4. Systems F7, F4 and the harmonic oscillator. Proposed: as stated; another flow adds only the derivatives of its potential. Alternative: also Henon-Heiles.
- P5. Predictive tools. Proposed: values for all terms, and the effective system at order 2 (Equation 10), which existing methods can integrate. For order 4 the invariant part depends on the momenta, so no such separable system exists; study p5 would use the values. Alternative: also the vector field and Jacobian of H_h, integrated with the Gauss methods.
- P6. R2 text. Proposed: record in `_config/research-question.md`, with this decision, that arms are compared through beta (order 2) or (g2, g3) (order 4). A pair of order 2 with different beta exists in the library: leapfrog, 1/24, and SABA2, (2 - sqrt 3)/24, a ratio of 3.73. The choice of the arms stays with the preregistration of p5. Alternative: leave the text unchanged until p5.
- P7. Range of steps. Drafting check, F7 at omega = 3, eps = 0.2, layer orbit: at 4 steps per period (h = 0.52) truncation 4 improves truncation 2 by a factor of 2 only; at 8 steps by 17, at 16 steps by 70. Proposed: the module reports the ratio of successive truncations and sets no limit; the limit is preregistered in p5. Alternative: a fixed warning threshold.

## Amendment D171 (2026-12-29)

Accepted with the tests of stage 02 (owner: "Εγκρίνω τα tests με τη διόρθωση του κριτηρίου 4").

### Acceptance criteria (amendment)

4. (replaces criterion 4) I1 to I3 for every table method and corrected method of sections A and B that is built and has an order of at most 4: |sum of the drift or of the kick weights - 1| and the terms below the declared order are at most 10^(2 - d), d the smaller of the digits of the table and the digits of the arithmetic. For the corrected methods d is at most 36, the number of decimals of LaskarRobutel2001 Table II. [1.2e-39 for ABA864, 9.1e-37 for SABAC6]

## Amendment D172 (2026-12-29)

Accepted with the report of stage 04 (owner: "Approved").

### Acceptance criteria (amendment)

7. (replaces criterion 7) O5, flow: the exact flow of H_h truncated at 0, 2, 4 over the time h differs from one step with orders 3, 5, 7 for both forms of leapfrog, and 5, 5, 7 for Forest-Ruth and SABAC2. At the state (q, phi, p, I) = (1.3, 0.7, 0.9, 0.2) of the suite, with omega = (sqrt 5 - 1)/2 and eps = 0.1, within 0.2 between h = 1/8 and 1/16; at any other state within 0.1 between h = 1/128 and 1/256. [second state (-0.8, 2.1, 1.4, 0.2): 7.22 and 7.55 at the large steps, 7.02 and 7.07 at the small ones, for leapfrog and Forest-Ruth at truncation 4]
16. (replaces the first sentence of criterion 16) A value, reading the stored coefficients of a `ModifiedHamiltonian`, and a step of the effective system allocate nothing after warm-up. The coefficients of a method are computed once, when the object is built; this may allocate.
17. Drift or kick weights that do not sum to 1, and a table with terms below its declared order in `invariant_part` and `effective_flow`, raise an argument error. No table of the library is refused, in binary32 and in 256-bit arithmetic.

### Algorithm (amendment)

3. (replaces the rule for the leading power) The leading power is the declared order of the method; criteria 4 and 17 check it against the coefficients.
