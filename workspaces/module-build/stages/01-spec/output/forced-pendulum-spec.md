# Spec: forced-pendulum

Status: approved at the stage 01 checkpoint, 2026-12-28 (D167), with open points P1 to P6 settled as proposed.

Library layer: Systems (the flow and its starts), with the period map above Integrators (open point P4). Milestone M7 (`_config/build-order.md`, row "M7 P5 (R2)"). "Derived" marks a statement derived while drafting. "Drafting check" marks a throwaway numerical check with a prototype in the session scratchpad: not a source, to be reproduced at stages 02 and 04.

## Scope

- Catalog row F7 (`_config/catalogs/systems.md`, section B): forced pendulum in autonomous form, two degrees of freedom. Use: research line R2 (`_config/research-question.md`), study p5.
- Prerequisites, all `verified`: integrator-catalog (splitting methods with their tangents, SABAC corrector, Gauss, Taylor reference), F4 (pendulum).
- In scope: (1) the flow, its exact partial flows, their Jacobians and the corrector pair; (2) the relative pendulum energy w and starts at a given w; (3) the period map (section phi = phi0 mod 2 pi) with its 2 x 2 Jacobian.
- Out of scope: the modified Hamiltonian (module shadow-hamiltonian); diffusion coefficients, escape and layer area (transport metrics); action-angle variables of the pendulum; dissipation; choice of omega, eps and step (study p5).
- Not read: Chirikov1979 and LichtenbergLieberman1992, the origin sources of the row. No equation below is quoted from them (P1).

## Equations

Notation. State (q, phi, p, I); omega > 0 forcing frequency; eps forcing amplitude, 0 <= eps < 1; V_q and V_phi partial derivatives. All equations are derived; Equation 1 is the form fixed in the catalog row.

1. Hamiltonian: H = p^2/2 + omega I + V(q, phi), V = -cos q (1 - eps cos phi).
2. Motion: q' = p, phi' = omega, p' = -sin q (1 - eps cos phi), I' = eps cos q sin phi. The motion of (q, p) does not depend on I: it is a pendulum with a periodically modulated strength.
3. Partial flows. Kinetic part p^2/2 + omega I: q += t p, phi += omega t. Potential part: p -= t V_q, I -= t V_phi, with V_q = sin q (1 - eps cos phi), V_phi = -eps cos q sin phi. Both are exact. The kinetic part is linear in I, so it is not |P|^2/2 of the other separable flows.
4. Hessian of V: V_qq = cos q (1 - eps cos phi), V_q,phi = eps sin q sin phi, V_phi,phi = -eps cos q cos phi.
5. Corrector function of the SABAC and SBABC methods (LaskarRobutel2001 Sect. 10). The double bracket of the potential with the kinetic part is W = V_q^2 = sin^2 q (1 - eps cos phi)^2. The term V_phi^2 is absent, because the kinetic part has no second derivative in I. Gradient: W_q = sin 2q (1 - eps cos phi)^2, W_phi = 2 eps sin^2 q sin phi (1 - eps cos phi).
6. Symmetries. S: (q, p) to (-q, -p). Reversor R: (phi, p) to (-phi, -p) with t to -t. Shift: (eps, phi) to (-eps, phi + pi), so eps >= 0 loses nothing. H has period 2 pi in q and in phi.
7. Relative energy: w = p^2/2 - cos q - 1 = p^2/2 - 2 cos^2(q/2). The second form has no cancellation near the saddle. w = 0 is the separatrix of the pendulum at eps = 0, w > 0 rotation, w < 0 libration.
8. Start at given w: p = +-sqrt(2 w + 4 cos^2(q/2)), I = 0. No start exists where the radicand is negative.
9. Relation of I and w, from H constant: omega (I(t) - I(0)) = w(0) - w(t) + eps (cos q cos phi at 0 minus the same at t). Hence |I(t) - I(0)| <= (max w - min w + 2 eps)/omega.
10. Exact orbits at every eps: q = p = 0, and q = pi, p = 0 (the saddle orbit). Their linear equations are x'' = -(1 - eps cos phi) x and x'' = +(1 - eps cos phi) x.
11. Growth rate of the saddle orbit: mu = 1 - eps^2/(4 (omega^2 + 4)) + O(eps^4), by expansion of the Riccati equation y' = 1 - eps cos phi - y^2, y = x'/x.
12. The orbit q = p = 0 has the period-map trace 2 cos(2 pi/omega) at eps = 0. It is unstable for |omega - 2| < eps/2 + O(eps^2), the main parametric resonance.
13. Separatrix splitting. On the separatrix p = +-2 sech t and sin q = +-2 tanh t sech t. The first-order difference of w between the unstable and the stable manifold of the saddle orbit at q = 0, phase phi0, is eps times the integral of p sin q cos(omega t + phi0), which is -A sin phi0 with A = 2 pi eps omega^2/sinh(pi omega/2), on both branches.
14. Time of half a libration or of one rotation near the separatrix: ln(32/|w|) (1 + O(w)), from the complete elliptic integral.
15. Estimated half-width of the stochastic layer: |w| about omega A. Equations 13 and 14 give the map w to w - A sin phi, phi to phi + omega ln(32/|w|); its local stretching parameter omega A/|w| is 1 at the border. This is an estimate for separated resonances, not a bound.
16. First-order resonances: eps cos q cos phi = (eps/2)(cos(q + phi) + cos(q - phi)), centres p = 0 and p = +-omega, half-widths 2 and sqrt(2 eps) in p. Overlap parameter (2 + sqrt(2 eps))/omega.

Consequence of Equation 9 for study p5 (derived). An orbit confined to a layer of bounded w has bounded I. Then <(I(T) - I(0))^2>/(2T) falls as 1/T at long times and is not a diffusion coefficient. Drafting check, 64 chaotic starts: at omega = 3, eps = 0.1 it falls from 6.0e-5 (10 periods) to 2.1e-7 (10^4 periods), and also at (5, 0.5) and (3, 0.5) while the mean square stays bounded. The study needs a time window below saturation, another transport measure, or another system (P6).

## Algorithm

1. One step: any table method, corrected method or Gauss method of the integrator catalog, with the partial flows of Equation 3; tangent by the same composition with Equation 4. No new integrator. Methods that treat the potential as a small perturbation gain nothing here, since V is not small; the corrected method SABAC2 still has order 4 in the step.
2. Period map P(phi0): start at phase phi0, take N equal steps of 2 pi/(omega N), read (q, p, I). No root search is needed, because phi is linear in time and the section is always a step boundary.
3. Between periods: set phi to phi0 exactly, reduce q modulo 2 pi by the library rule (D28) and count the turns. So P is the same map in every period and phases do not collect round-off. I is not reset.
4. Jacobian of P in (q, p): the entries of the 4 x 4 tangent of N steps in the rows and columns of q and p. This block is exact, by the structure in invariant I4.
5. A non-finite state gives a non-finite state and a status; nothing throws in a step.

## Invariants

- I1: H is constant along the flow; along a symplectic method its error stays bounded on regular orbits, without drift beyond round-off.
- I2: every one-step map and P are symplectic; the determinant of the 2 x 2 Jacobian of P is 1.
- I3: S commutes with every step. A palindromic method satisfies P R P = R at phi0 = 0 and phi0 = pi.
- I4: tangent columns: a change of (q, p) never changes phi; a change of I changes only I. These entries are exactly 0.
- I5: q = p = 0 is kept exactly in floating point. q = pi is not, since the sine of the rounded pi is not 0; the departure grows at the rate mu.
- I6: at eps = 0, I is constant bitwise and (q, p) is the pendulum F4.

## Compute

Independent orbits are data parallel over starts, phases and step sizes: GPU candidate through the existing ensemble kernel, isbits state of 4 numbers plus up to 16 for the tangent. The per-period reset and count stay in the orbit loop. Results do not depend on the thread count or the chunk size, bitwise. The CPU is the reference; CPU and GPU agree on regular orbits within the budget B(n) of integrator-catalog-spec; chaotic orbits are compared by statistics only. Drafting check: PEFRL costs 0.11 microseconds per step on one CPU thread, without allocation.

## Oracle

- O1: Taylor series reference (catalog R1) in 256-bit arithmetic for states, and in double-double the order-8 table S12 for the period map.
- O2: automatic differentiation for the gradient, the Hessian and the corrector pair.
- O3: closed forms: Equations 11, 12, 13 and 14, and the leapfrog rate at the saddle for eps = 0, 2 asinh(tau/2)/tau (derived: trace 2 + tau^2).
- O4: a second code with its own right-hand side (SciPy, DOP853).

## Acceptance criteria

B(n) is the round-off budget defined in integrator-catalog-spec, "Acceptance criteria"; eps_T is the epsilon of the element type; tau is the step. Values in brackets are drafting checks.

1. Gradient, Hessian and corrector pair agree with O2 at 1000 seeded points (omega in 1 to 6, eps in 0 to 1, |q|, |phi| <= 3) to 16 eps_T absolute, in binary64 and double-double. [8 eps, the Hessian of W]
2. Partial flows: equal to Equation 3 in 256-bit arithmetic to 16 eps_T times the largest state component; forward then backward returns the start to the same bound.
3. Orders at omega = 3, eps = 0.2, 8 time units, against O1: leapfrog 2.0, Forest-Ruth, PEFRL and SABAC2 4.0, Yoshida order 6 at 6.0, each within 0.15, from steps above the round-off floor. [2.00, 4.00 to 4.02, 4.00, 6.01]
4. Energy at omega = 3, eps = 0.2, start (0.5, 0.3, 0.3, 0), 1000 periods, 40 steps per period: error of H at most 1e-6 with PEFRL and 1e-10 with S12. [7.1e-8, 4.2e-12]
5. Symmetry: S commutes bitwise with 1000 periods without the reduction of q. P R P = R for three regular starts, 200 periods, at phi0 = 0 and pi, to 1e-10. [1.1e-12]
6. Period map against O1 after 10 periods, start (0.5, 0.3), phi0 = 0.3: S12 with 40 steps per period to 1e-12 [4.5e-15]; order 2.0 for leapfrog and 4.0 for Forest-Ruth, within 0.1.
7. Jacobian of P: |det - 1| <= 64 eps_T max(1, |J|^2) over 1000 periods, on a regular and a chaotic start [17 eps]; agreement with central differences to 1e-6 relative; the zero entries of I4 are exactly 0.
8. Phase at the end of a period, before the reset: |phi - phi0 - 2 pi| <= 4 k N eps_T, with k drifts per step. [92 eps at N = 100, PEFRL]
9. Exact orbits: q = p = 0 stays exactly 0 for 10^4 periods. Growth rate at the saddle from the trace of the period map with S12, 400 steps per period: 1 to 1e-12 at eps = 0; Equation 11 to 5e-3 eps^4 at (omega, eps) = (3, 0.2), (5, 0.5), (2, 0.2). [at most 1.4e-3 eps^4]
10. Centre: trace 2 cos(2 pi/omega) to 1e-12 at eps = 0. Edges of the unstable interval near omega = 2 agree with 2 -+ eps/2 to 0.1 eps^2 at eps = 0.1 and 0.02. [0.035 eps^2]
11. Splitting: w on the unstable minus the stable manifold at q = 0, p > 0, found by bisection on p, against Equation 13 for omega = 2, 3, 5 and eight phases: residual at most 0.02 A at eps = 0.01, and it falls by a factor of 80 to 120 from eps = 0.01 to 0.001. [at most 1.2e-3 A; 100]
12. Leapfrog rate at the saddle, eps = 0, tau = 0.2 and 0.05: O3 to 1e-11.
13. eps = 0: I constant bitwise; (q, p) equal to F4 to B(n) over 1000 periods on a librating start; time of Equation 14 at |w| = 1e-4 to 1e-3 relative. [5e-5, elliptic integral only]
14. Starts: w of the start from Equation 7 (second form) returns the requested w to 8 eps_T max(1, |w|) absolute, for w from 1e-12 to 1 in size and q over a full turn; a start that does not exist returns a status, never a value. [3 eps]
15. Layer width, 10^5 periods from a start 1e-7 from the saddle orbit, PEFRL, step near 0.05: the largest w at q = pi and the smallest w at p = 0 lie within a factor 3 of omega A for (omega, eps) = (3, 0.1), (5, 0.1), (5, 0.5), (7, 0.5). [ratios 0.85 to 2.5]
16. Bound of Equation 9 holds on every orbit of criterion 15, with the measured range of w.
17. O4 agrees with S12 on three regular orbits after 100 periods to 1e-8. [9.3e-11]
18. A step and the period map allocate nothing after warm-up. Wrong input (omega <= 0, eps outside [0, 1), N < 1) raises an argument error; non-finite states follow Algorithm 5. The CPU result is bitwise equal for 1, 2 and 4 threads.

## Sources

- LaskarRobutel2001, Sect. 10: corrector of the SABA and SBAB methods (through the verified rows of integrator-catalog).
- JorbaZou2005, Secs. 2 and 3: Taylor reference (row R1).
- Chirikov1979 and LichtenbergLieberman1992: origin of the catalog row, not read, not used for any number.

## Inconsistencies

1. The catalog row gives "known separatrix". This holds at eps = 0 only; at eps > 0 the saddle orbit is exact and the separatrix is split (Equation 13).
2. The library text for separable flows says that the kinetic part is |p|^2/2. This flow has p^2/2 + omega I, so it supplies its own drift, drift Jacobian and vector field, and the text needs the wider wording at stage 03. The splitting and corrected methods need no change (drafting check: all orders of criterion 3 hold).
3. `_config/research-question.md` (R2) asks for D_J(T) = <[J(T) - J(0)]^2>/(2T) and does not define J. With J = I it is not a diffusion coefficient inside one bounded layer (P6).

## Open points

- P1. Sources. Proposed: keep every equation derived and checked by O1 to O4, and cite Chirikov1979 and LichtenbergLieberman1992 as origin only. Alternative: obtain Chirikov1979 first and add its equation numbers (needs a download approval).
- P2. Range 0 <= eps < 1. Proposed: as stated, so that the strength of the pendulum keeps its sign. Alternative: any finite eps.
- P3. Closed forms of Equations 11 to 16. Proposed: tests only, not library functions. Alternative: deliver A and the layer estimate for use by study p5.
- P4. Placement. Proposed: flow and starts in Systems, period map in Integrators next to the section tool. Alternative: the period map in the transport module.
- P5. Reset of the phase at each period. Proposed: as in Algorithm 3. Alternative: let phi run, with round-off that grows with time.
- P6. Bounded I. Proposed: this module is built as is, and the transport measure is decided at the spec of the transport metrics, before any preregistration of p5. Alternative: settle it now, for example by a second forcing frequency or a coupled pendulum, which gives a third degree of freedom and lets orbits drift along the layer; this changes the catalog row.

## Amendment D169 (2026-12-29)

Accepted with the report of stage 04 (owner: "Ναι, προχώρα στο στάδιο 05").

19. The section phase satisfies |phi0| <= 2 pi and is finite in the element type of the flow; the step 2 pi/(omega N) is finite and positive. Otherwise an argument error. A state of another element type than the flow is refused. The state after one period is equal bit for bit with and without the Jacobian. A start has at least the precision of the flow.

The two-trajectory estimators are outside the scope of the period map: its state has no separation rule.

## Amendment D172 (2026-12-29)

With module shadow-hamiltonian (D170; owner: "Approved").

20. `PeriodMap` also accepts the effective system of a `ForcedPendulum` (shadow-hamiltonian-spec, Equation 10), with the forcing frequency of that pendulum; criteria 18 and 19 hold for it. The flow type is a third type parameter. For a `ForcedPendulum` the map, its inverse and both Jacobians keep their bits. [equal to the code of commit 0707a69 for four methods, binary64 and double-double, four settings, 200 periods]

## Amendment D174 (2026-12-29)

Open point P6 and inconsistency 3 are settled: research line R2 now defines J as the relative energy w (Equation 7), read once per pass of the saddle, with the time in passes. The module does not change. Read at the section phase pi/2, omega (I - I0) = w0 - w holds (Equation 9; largest error 3e-8 over 4096 periods), but passes in progress at the section hide the linear range.
