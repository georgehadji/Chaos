# Spec: spin-precession

Library layer: Systems. Milestone M7 (`_config/build-order.md`, row "M7 P5 (R2)", added by D146). Status: approved without a presented checkpoint, 2026-12-26 (D149: the owner asked for the whole run without approval questions). Design decisions: D146, D147, D148, D149.

## Scope

- Catalog row (`_config/catalogs/systems.md`): F8, averaged precession of the spin axis of a planet under a given orbital forcing.
- Prerequisites, all `verified`: integrator-catalog (S8 PEFRL, G2 Gauss), naff-fma (frequency of a complex series).
- In scope: (1) the orbit as a function of time, from a table or from a quasiperiodic series; (2) the spin flow with the constants of the Earth, with and without the Moon; (3) starts at a given obliquity and precession angle; (4) obliquity and precession signal of a state; (5) the frame of the La2010 files.
- Out of scope: tides, the lunar orbit normal as a vector of its own (assumption: the lunar torque is averaged about the orbit normal of the Earth, notes open point 9), an own orbital solution, tangent dynamics, figures.

## Equations

Notation. eps obliquity, X = cos eps, psi general precession in longitude, i and Omega inclination and node of the orbit, e eccentricity, t in years, rates in arcsec/yr converted to rad/yr.

1. Orbit variables. p = sin(i/2) sin Omega, q = sin(i/2) cos Omega: LaskarJoutelRobutel1993 Box 1. k = e cos varpi, h = e sin varpi: README of the La2010 files (Laskar2011).
2. Orbit normal (derived from 1). n = (2 p c, -2 q c, 1 - 2 (p^2 + q^2)), c = sqrt(1 - p^2 - q^2).
3. Spin vector. ds/dt = -T(X, t) n x s, X = s . n: LaskarRobutel1993 Box 1, Eq. (2), p. 609 (there with T = alpha X).
4. Rate. T(X, t) = c1 X + c4 S0 X + c2 (2 X^2 - 1)/sqrt(1 - X^2) + c3 (6 X^2 - 1) - p_g, S0 = (1 - e^2)^(-3/2)/2 - 0.522e-6, constants in LaskarJoutelRobutel1993 Box 1. The c2 term is the derivative of Eq. (3) there; the printed T lacks the square root (D146). The term -2 C(t) of the printed T belongs to the moving frame of psi and is absent in the vector form (D147).
5. Potential. W(X, t) = (c1 + S0 c4) X^2/2 - c2 X sqrt(1 - X^2) + c3 (2 X^3 - X) - p_g X, with dW/dX = T: LaskarJoutelRobutel1993 Box 1, below Eq. (3), without C(t).
6. Canonical form, a test only. dpsi/dt = T - 2 C - X/sqrt(1 - X^2) (A sin psi + B cos psi), dX/dt = sqrt(1 - X^2) (B sin psi - A cos psi), A, B, C in LaskarJoutelRobutel1993 Box 1. The second equation has the sign that follows from Eq. (3) there, as in NerondeSurgyLaskar1997 p. 978, not the printed sign of Eq. (2).
7. Precession angle in the orbit plane (derived). With ex = (1 - 2 p^2, 2 p q, -2 p c) and ey = n x ex, s = X n + sqrt(1 - X^2) (sin psi ex + cos psi ey). The precession signal is w = s . ey + i s . ex = sin(eps) exp(i psi).
8. Without the Moon. c1 = c2 = c3 = 0; c4 is proportional to the spin rate nu (LaskarJoutelRobutel1993 Box 1, below Eq. (3): c4 contains (C - A)/C, proportional to nu^2, over nu).
9. One forcing line (derived). For i, e constant and Omega = nu1 t + const, W(X) + nu1 s_z is constant.
10. Series La2004. zeta = q + i p = sum a_j exp(i (nu_j t + phi_j)): Laskar2004a Eq. (26), Table 5 (24 terms). z = k + i h: Eq. (25), Table 4 (26 terms). Ecliptic and equinox J2000, fitted over -15 to +5 Myr.
11. Frame of the La2010 files (D148). Third axis: pole of the invariable plane, inclination 1.5787 deg and node 107.5823 deg on the ecliptic J2000 (Zeebe2022 Sect. 2.1.3). First axis: ascending node of that plane on the equator J2000, with the obliquity of J2000, 23 deg 26' 21.448" (NerondeSurgyLaskar1997 p. 985).

## Algorithm

1. Table forcing: k, h, q, p at equally spaced knots, one cubic spline with continuous second derivative and not-a-knot ends per component. A time outside the knots gives a non-finite orbit.
2. State (s, t). The flow splits into two exact parts: the advance of t with s fixed, and the rotation of s about the frozen n(t) by the angle -T tau, which conserves X, hence T. The parts are composed with the table of Omelyan2002 Eqs. (20), (22) (catalog S8); all its substep times stay inside the step.
3. The full vector field (Equation 3 with dt/dt = 1) is supplied for the Gauss cross-check.
4. Floor of the c2 term: it is set to 0 where sin(eps) of the current state is below 1e-6. Above the floor the term moves the axis by at most |c2 tau| per kick, so it needs no larger floor (D149, replaces the floor on sin(eps0) of D147).
5. Obliquity from atan(|n x s|, n . s), accurate at 0 and 180 deg.

## Invariants

- I1: |s| = 1 up to rounding, no secular drift beyond a random walk.
- I2: Equation 9 for one forcing line, all small terms on.
- I3: the map of a palindromic table is reversible.

## Compute

Independent orbits, data parallel over the start grid. CPU threads only: a step costs well below 1 microsecond and the study grid fits in minutes, so no GPU kernel is claimed and no CPU-GPU tolerance is set. State: 4 numbers per orbit; the table (4 numbers and 4 slopes per knot) is shared and read-only. Results do not depend on the thread count, bitwise.

## Oracle

- O1: closed form for a fixed orbit; O2: the invariant of Equation 9; O3: the canonical equations 6 with an independent Runge-Kutta integrator; O4: Gauss collocation with three stages; O5 (method replaced by D151): SciPy (DOP853, own spline) on the real La2010a file.

## Acceptance criteria

1. Fixed orbit: after 18 Myr the axis agrees with the rotation by -T t about n to 1e-9 rad, for the four constant sets.
2. |s| - 1 at most 1e-12 after 36 Myr at 1000 years per step.
3. One forcing line, Moon constants: Equation 9 holds to 1e-10 of alpha over 18 Myr at 1000 years, and its error falls with order at least 3.7 between steps of 8000 and 4000 years.
4. Equations 6, corrected, agree with the vector form to 1e-4 deg over 2 Myr; with the printed sign the difference exceeds 1 deg.
5. PEFRL at 1000 years against Gauss with three stages at 500 years, five forcing lines, 18 Myr: at most 1e-4 deg, with and without the Moon.
6. Spline: reproduces a cubic polynomial to 1e-12 relative; error order at least 3.7 on a sine; knots reproduced exactly; non-finite outside the knots.
7. Normal and frame vectors: orthonormal to 1e-14; the start at (eps, psi) returns eps and psi to 1e-12 rad for eps from 0 to 180 deg.
8. Constants: c1 + S0 c4 at the present e agrees with 54.93 arcsec/yr (NerondeSurgyLaskar1997 p. 976) to 0.02.
9. La2004 series, no Moon, present spin, future 1 Myr from the present state: minimum 15 and maximum 32 deg, each within 1 deg (LaskarJoutelRobutel1993 p. 615; D148).
10. Frequency of the signal w of a regular orbit, by the verified frequency estimator, agrees with the mean advance of the unwrapped psi to 1e-3 arcsec/yr over 16 Myr.
11. Reversibility: 18 Myr back and forth returns the axis to 1e-9 rad on a regular orbit.
12. Float64 and Double64 agree to 1e-8 deg after 2 Myr on a regular orbit.
13. A step allocates nothing after warm-up; wrong input (fewer than 4 knots, unequal lengths, spacing not positive, spin ratio not positive, spin ratio other than 1 with the Moon) raises an argument error; a non-finite state gives a non-finite state.
14. [real file] La2010a: the inclination at t = 0 to the ecliptic J2000 is below 0.001 deg (D148); a file with another SHA-256 is rejected.
15. [real file] psi_dot at t = 0 from Equation 6, ecliptic J2000, agrees with 50.290966 arcsec/yr (LaskarJoutelRobutel1993 Box 1) to 0.002.
16. [real file] Present Earth with the Moon, 18 Myr backward: obliquity inside 23.3 +/- 1.3 deg with 0.1 deg of tolerance per end; mean precession rate 50.4712 arcsec/yr to 0.02 (LaskarJoutelRobutel1993 pp. 615, 617).
17. [real file] O5 agrees to 0.001 deg after 18 Myr on regular orbits, with and without the Moon.

Criteria marked [real file] run at stage 04 only; the file stays outside the repository.

## Sources

LaskarJoutelRobutel1993 (Box 1, pp. 615 to 617), LaskarRobutel1993 (Box 1, p. 609), NerondeSurgyLaskar1997 (pp. 976, 978, 985), Laskar2004a (Eqs. (25), (26), Tables 4, 5), Laskar2011, Zeebe2022 (Sect. 2.1.3), Omelyan2002 (Eqs. (20), (22)). Reading notes: `workspaces/literature-review/stages/04-synthesize/output/planetary-obliquity-notes.md`.

## Amendment D150 (2026-12-26)

The bound of criterion 3 was set without an estimate and is below the truncation error of the method. Measured at 1000 years: 1.1e-9 (eps 0.4), 1.6e-9 (1.0), 1.4e-8 (2.2 rad), order 4.00 from 4000 to 250 years.

### Acceptance criteria (amendment)

3. One forcing line, Moon constants: Equation 9 holds to 1e-7 of alpha over 18 Myr at 1000 years, and its error falls with order at least 3.7 between steps of 8000 and 4000 years.

## Amendment D151 (2026-12-26)

Criterion 15 had a bound set without an estimate, and the adaptive method of O5 loses accuracy at the knots. Both numbers of the first runs are in the verification report.

### Acceptance criteria (amendment)

15. [real file] psi_dot at t = 0 from Equation 6, ecliptic J2000, agrees with 50.290966 arcsec/yr to 0.01.
17. [real file] A second code (own reading of the file, SciPy spline, classical Runge-Kutta with steps that divide the knot spacing) agrees to 0.001 deg after 18 Myr on regular orbits, with and without the Moon.

## Amendment D158 (2026-12-26)

Adds the tangent dynamics of the spin axis, for study `obliquity-indicators` (D157). It replaces "tangent dynamics" in the out-of-scope list and the rule that a tangent method on this flow raises an error. Prerequisites, all `verified`: the indicators FLI, MEGNO and SALI (catalog rows I5, I8, I2).

### Equations (amendment)

12. Derivative of the rate (derived from Equation 4). dT/dX = c1 + c4 S0 + c2 X (3 - 2 X^2)/(1 - X^2)^(3/2) + 12 c3 X; dT/d(e^2) = c4 X (3/4) (1 - e^2)^(-5/2). The c2 term is 0 where sin eps is below 1e-6, as in Equation 4.
13. Tangent of the rotation (derived from Equation 3 and Algorithm 2). With angle theta = -T tau, C = cos theta, S = sin theta and image r, a change (ds, dn, d(e^2)) gives dX = ds . n + s . dn, dT from Equation 12, and dr = C ds + S (dn x s + n x ds) + (1 - C) (dX n + X dn) - tau dT (n x r).
14. Change of the start time (derived from Equations 1 and 2). dn and d(e^2) are the time derivatives of the orbit normal and of e^2: from the derivative of the spline or of the series.
15. Tangent plane. Deviations of the axis satisfy s . ds = 0; at a fixed time they form a plane, and the flow keeps areas in it.
16. Fixed orbit (derived). A deviation in obliquity grows by sqrt(1 + (T'(X) sin^2(eps) t)^2), T' = dT/dX; a deviation along the precession keeps its length.
17. One forcing line (derived from Equation 9). At a stationary axis of the frame that turns with nu1, mu = T X + nu1 s_z and rate^2 = mu T' sin^2(eps) - mu^2: growth rate of a saddle if positive, minus the square of the frequency of a centre if negative.

### Algorithm (amendment)

4. The advance of t has the identity as its tangent. The rotation has Equation 13, with one column for each component of the axis and one for the time. The parts are composed in the order of the flow.
5. A start frame: two orthonormal vectors in the tangent plane, without a time component. The indicators are computed by the verified library indicators from this frame. No new indicator is added.

### Invariants (amendment)

Tangent plane kept; area in the plane kept; the tangent of the inverse step is the inverse of the tangent.

### Compute (amendment)

CPU only, orbits independent.

### Oracle (amendment)

Closed forms of Equations 16 and 17; central differences of the flow.

### Acceptance criteria (amendment)

18. One step of 1000 years, obliquity 5 to 175 deg, both constant sets, La2004 series: the three axis columns agree with central differences to 1e-9, the time column to 1e-7 relative.
19. Fixed orbit, 18 Myr, both constant sets: both growths of Equation 16 to 1e-10 relative.
20. One forcing line, both constant sets, every saddle and centre: the rate from one step agrees with Equation 17 to 1e-6 relative at 1000 years; with the Moon constants the error falls with order at least 3.7 between 1000 and 500 years.
21. One step: tangent plane and area kept to 1e-14, inverse tangent times tangent equal to the identity to 1e-13.
22. FLI and MEGNO of the library on a fixed orbit agree with the values computed from Equation 16 to 1e-9.
23. The start frame is orthonormal and tangent to 1e-14, with time component exactly 0, for obliquity 0 to 180 deg; a tangent step allocates nothing after warm-up.
24. [real file] La2010a, start 36 Myr before present, 0.5 Myr, with and without the Moon, regular and chaotic starts: the growth agrees with central differences of nearby orbits to 1e-6 relative. No criterion uses the interval 0 to 36 Myr before present (D157 (4)).

The tests for the argument error of the tangent methods are replaced by criterion 18. All other criteria stay.

## Amendment D168 (2026-12-28)

From the code audit and performance review of the whole package (owner: "research how to optimize the julia programs, using the optimal architecture, programming paradigms and design patterns and fix all bugs."). A non-finite spin angle gives a non-finite state; `sincos` threw a `DomainError`. The Jacobian of the kick evaluates the orbit elements once (931 to 628 ns, equal bits). Tests `test/spin-precession/sp_d168.jl`.

## Amendment D176 (2026-12-29)

The guard of Amendment D168 for a non-finite angle is a select on the argument of `sincos` and not a branch. The branch left the sine unchanged but altered the rounding of the kick, and chaotic orbits amplify that. Run `base` of study `moon-obliquity` (6804 starts, 36 Myr) is again equal to its committed table in all printed digits; with the branch 1977 rows differed. There is no bit test in the suite, because the last bits may differ on another processor; run `j2000` of study `moon-obliquity-epochs` is the check. The tangent dynamics still rounds differently from the version before D168.

## Amendment D178 (2026-12-29)

Approved by the owner ("Yes, start").

Adds what study `moonless-obliquity-gyr` needs to take its forcing from published N-body states: the elements of an orbit from a state, and a finer table from coarse samples. The reading of the published files stays in the study script. Nothing that exists changes.

### Equations (amendment)

18. Elements from a relative state (r, v) with gravitational parameter mu (standard two-body relations; the variables are those of Equation 1). n = r x v / |r x v|, c = sqrt((1 + n_z)/2), p = n_x/(2c), q = -n_y/(2c): the inverse of Equation 2. Eccentricity vector e = v x (r x v)/mu - r/|r|; k = e . f, h = e . g with f = (1 - 2 p^2, 2 p q, -2 p c), g = (2 p q, 1 - 2 q^2, 2 q c).
19. Refinement by a windowed sinc (derived). For samples y_j at spacing D, y(t) = sum over |x - j| <= L of y_j w(x - j), x = t/D, w(u) = sinc(u) K(u), sinc(u) = sin(pi u)/(pi u), K the Kaiser window of half width L + 1/2 and shape beta. The weights are divided by their sum. L = 24, beta = 12. The approved text had beta = 9, the value of the design check, which did not divide the weights. With the division that value gives an error of 1.6e-6 and misses criterion 28; beta = 12 gives 1.3e-7. The passed band then ends near 54 arcsec/yr, and the lines of the orbit lie below 30.

### Algorithm (amendment)

6. The fine table has m points per coarse interval and holds only times with a full window: it is shorter than the samples by L intervals at both ends. The coarse samples stay unchanged. The spline of Algorithm 1 goes through the fine table.

### Compute (amendment)

One pass over the samples per solution, before the orbits start. CPU only.

### Oracle (amendment)

Closed form of the two-body orbit; the quasiperiodic series of Equation 10, known at every time; on the real files, an own N-body integration of the same initial state (REBOUND, WHFast with the settings of the published runs).

### Acceptance criteria (amendment)

25. Elements from a state built from known elements, eccentricity 0 to 0.4, inclination 0 to 90 deg, all angles, three values of mu: k, h, q and p return to 1e-13.
26. The elements do not depend on the position on the orbit: the same orbit at 24 anomalies gives equal elements to 1e-13.
27. A constant is reproduced to 1e-14, every coarse sample exactly, and the ends of the fine table are where Algorithm 6 puts them, to 1e-9 of the spacing.
28. La2004 series, samples every 10 000 years, refined to 1000 years, 14 Myr: largest error of k, h, q and p at most 1e-6. The design check of the study gave 7e-7 before this criterion was written.
29. Too few samples for one window, m below 1 or a non-finite sample raises an argument error; a non-finite state gives non-finite elements.
30. [real file] One published solution outside the panel of the study: the elements at the first two samples agree with an own integration to 1e-5 in k and h and 2e-6 in q and p. Seen before this criterion was written: 8e-6 and 1e-6.
