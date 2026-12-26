# Verification: spin-precession

Spec: `../../01-spec/output/spin-precession-spec.md` (criteria 1 to 17, Amendments D150, D151). Raw output: `spin-precession-verify-log.txt`. Orbit file: La2010a_alkhqp3L.dat, SHA-256 in `src/Systems/orbit_forcing.jl`, read from a folder outside the repository. Checkpoint waived by the owner (D149); report accepted on 2026-12-26 (D156).

## Evidence

"T" = package test, "V" = verify scripts on the real file.

| Criterion | By | Evidence | Verdict |
|-----------|----|----------|---------|
| 1 fixed orbit | T | 12 cases within 1e-9 rad of the rotation after 18 Myr | PASS |
| 2 norm | T | below 1e-12 after 36 Myr | PASS |
| 3 one line | T | 1.1e-9, 1.6e-9, 1.4e-8 of alpha at 1000 years; order 4.00 from 4000 to 250 years | PASS (bound of D150; the first bound, 1e-10, failed) |
| 4 canonical equations | T | corrected form within 1e-4 deg over 2 Myr; printed sign off by more than 1 deg | PASS |
| 5 Gauss | T | within 1e-4 deg, with and without the Moon | PASS |
| 6 spline | T | cubic to 1e-12, order above 3.7 | PASS |
| 7 vectors and starts | T | 200 seeded points | PASS |
| 8 alpha | T | within 0.02 of 54.93 arcsec/yr | PASS |
| 9 future 1 Myr, no Moon | T | 15.4 to 32.4 deg | PASS |
| 10 frequency | T | NAFF against phase advance within 1e-3 arcsec/yr | PASS |
| 11 reversible | T | within 1e-9 rad | PASS |
| 12 Double64 | T | within 1e-8 deg over 2 Myr | PASS |
| 13 allocations, errors | T | 0 bytes; argument errors; non-finite states | PASS |
| 14 frame | V | inclination at t = 0: 0.0001 deg; a wrong hash is rejected | PASS |
| 15 psi_dot(0) | V | 50.2846 against 50.2910 arcsec/yr, off by 0.0064 | PASS (bound of D151; the first bound, 0.002, failed) |
| 16 present Earth | V | 21.98 to 24.54 deg; 50.4749 against 50.4712 arcsec/yr | PASS |
| 17 second code | V | 13 regular orbits within 9.0e-4 deg after 18 Myr at 100 years per step; the three chaotic ones (1.22 at 23.4 and 40, 1.6 at 40 deg) differ by tens of degrees, as expected | PASS |

Step and sampling on the real file: 500 against 1000 years per step, at most 8.1e-4 deg on the 13 regular orbits. Knots every 2000 against 1000 years: 0.003 to 2.3 deg in the position of the axis at the end; this is mostly phase. The study checks the obliquity and the zones on the thinned table (run `thin`). Cost: about 0.2 microseconds per step.

`spin-precession-step.png`: four regular orbits against a run at 125 years. With the Moon the error follows order 4 up to 1000 years per step, where it is 7.4e-5 deg; without the Moon it reaches the rounding level of 1e-7 deg below that step. It jumps to between 2e-3 and 6e-2 deg at 2000 years, because a step then crosses a knot of the spline. The step must not exceed the knot spacing.

## Independent review

A second agent (Sonnet) got the spec and the code, not the notes. No CRITICAL or HIGH finding. It derived the signs, the normal, the plane axes, W, Equation 9, the spline rows and the frame, and compared both La2004 tables with the extracted ones without a difference.

| Severity | Finding | Fix |
|----------|---------|-----|
| MEDIUM | a run that ends on a table knot could give NaN by rounding of the time | margin of 1e-6 knot spacing; test |
| MEDIUM | no test fixed the values of c2, c3, p_g and the offset of S0 | two values of Equation 4 computed outside Julia; dW/dX = T |
| LOW | pole of the frame untested without the file | test |
| LOW | infinite time raised an error; `every = 0` raised the wrong error | NaN; argument error; tests |
| LOW | `hamiltonian` returned a number that is not conserved | removed |
| LOW | the second code took its constants from the library | typed again and compared |
| LOW | rounding of Float64 input in Double64 series | stated in the docstring |

Found by criterion 14 before the review: `la2010_frame` had the wrong sign of the pole of the equator. The package tests had passed with it. Fixed, and tested without the file.

## Not verified

- The lunar model itself (averaging about the orbit normal of the Earth) is an assumption of the letter.
- Criterion 17 shares the start vectors with the library; criterion 14 checks the frame they come from.
- No CPU-GPU comparison: no kernel is claimed.
