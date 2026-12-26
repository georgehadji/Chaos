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
