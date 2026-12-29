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

## Amendment D158: tangent dynamics (2026-12-26)

Spec: criteria 18 to 24. Raw output: `spin-precession-tangent-verify-log.txt`. The checkpoint was waived by the owner (D159). No run on the real file used the interval 0 to 36 Myr before present.

| Criterion | By | Evidence (worst value) | Verdict |
|-----------|----|------------------------|---------|
| 18 one step against differences | T | axis columns 4.3e-11 (bound 1e-9), time column 2.4e-9 relative (1e-7) | PASS |
| 19 fixed orbit | T | 4.1e-12 relative (1e-10) | PASS |
| 20 saddle and centre rates | T, V | 2.2e-7 relative at 1000 years (1e-6); the error falls 16 times per halving, `spin-precession-tangent-order.png` | PASS |
| 21 plane, area, inverse | T | 3.3e-16, 4.4e-16 (1e-14), 6.0e-16 (1e-13) | PASS |
| 22 FLI and MEGNO on a fixed orbit | T | 4.0e-12 (1e-9) | PASS |
| 23 start frame, allocations | T | 1.3e-15 (1e-14), time component exactly 0, 0 bytes | PASS |
| 24 real file | V | eight starts, growth 2.2 to 65: 1.0e-9 relative (1e-6) | PASS |

Five mutants of the prototype (no c2 term, time column zero, wrong sign, no eccentricity term, frame not orthonormal) were each caught by at least one criterion.

Step size on 36 to 72 Myr before present, 1000 against 500 years: FLI and MEGNO of the four regular starts agree in all printed digits. On chaotic starts they do not (FLI 45.8 against 108.5 at 58 deg with the Moon): a chaotic orbit is not reproduced to the end, and close to an edge of the zone it can also stay at the edge for a time that depends on the step. The class of all eight starts is the same.

### Independent review

A second agent (Sonnet) got the spec and the code, not the notes. It derived Equations 12 to 17 again and found spec and code correct; `kick_jacobian` agrees with differences in 256-bit arithmetic to about 1e-15. No CRITICAL or HIGH finding.

| Severity | Finding | Fix |
|----------|---------|-----|
| MEDIUM | the random start frame of `propagate` has a component in time and biases the indicators without an error | warning in the documentation of `spin_frame` and in the user documentation; the size was measured (implementation notes) |
| LOW | near the poles the tangent loses digits: 2e-10 relative at sin eps = 1e-4, 2e-4 at 1e-6 | none; the model itself is not resolved there (the c2 term turns the axis by radians per step) |
| LOW | a tangent step in Double64 on a table allocates; criterion 23 was tested in Float64 | none; the plain step did so before; stated in the notes |
| LOW | a table with abs(q + i p) above 1 stops the tangent with a domain error | none; such an orbit does not exist |

### Not verified

- No comparison with a second code: the closed forms and the differences are the oracle.
- No GPU run.

## Amendment D178: orbits from N-body states (2026-12-29)

Spec: criteria 25 to 30. Accepted by the owner ("Accept and push"). Raw output: `spin-precession-states-verify-log.txt` (`verify/spin-precession-states.jl`). The real file is the first 8 MB (33 Myr) of solution p50 of the record of the study, which is outside its panel; the own integration covers 20 Myr.

| Criterion | By | Evidence (worst value) | Verdict |
|-----------|----|------------------------|---------|
| 25 elements from a state | T | 600 states within 1e-13; the normal within 1e-14 | PASS |
| 26 place on the orbit | T | 24 anomalies within 1e-13 | PASS |
| 27 constant, samples, ends | T | three values of m | PASS |
| 28 La2004 series | T | 1.3e-7 (1e-6) | PASS |
| 29 wrong input | T | seven cases | PASS |
| 30 real file | V | k, h 1.9e-8 (1e-5); q, p 1.2e-10 (2e-6). Over all 2000 samples of 20 Myr: 1.1e-7 and 4.4e-9 | PASS |

The bounds of criterion 30 were written from a comparison one step (8 days) beside the sample. At the exact step the agreement is about 500 times better, so the bounds are loose and the number itself is the evidence.

Refined against integrated orbit every 1000 years over 19.7 Myr: k and h 1.0e-4, q and p 6e-6. The difference is the short-period part, which samples every 10 000 years do not hold. Its effect on the obliquity, 360 starts at each of eight spin rates, next to a control with the start moved by 3e-4 deg:

| | Refined orbit | Control |
|---|---|---|
| median difference over 3 Myr | at most 0.0009 deg | 0.0009 deg |
| median difference over 19.7 Myr, spin 1.22 | 1.9 deg | 1.5 deg |
| the same, other spin rates | at most 0.015 deg | 0.008 deg |
| Kolmogorov-Smirnov distance of the largest obliquity | at most 0.064 | 0.053 |

A single line of unit amplitude is carried to 4.4e-6 up to 0.42 cycles per sample (54 arcsec/yr) and fails at 0.45 (2e-2).

Nothing that existed changed: the control run of the earlier studies (run j2000 of `moon-obliquity-epochs` against run base of `moon-obliquity`) gives all 6804 rows again, digit for digit.

### Independent review

A second agent (Sonnet) got the spec, the code, the reader and the integration script, not the notes. It derived Equations 18 and 19 again and found them, the reader and the change of coordinates correct. No CRITICAL or HIGH finding.

| Severity | Finding | Fix |
|----------|---------|-----|
| MEDIUM | a non-finite last sample was accepted, because it enters no knot | the samples are checked; one assertion added to AC29 |
| MEDIUM | criterion 30 compared one step beside the sample, so an error of 3e-6 would pass | the integration writes at the step of the samples; bounds unchanged |
| LOW | the window reached to 24.5 samples on one side, the spec says 24 | code follows the spec; criterion 28 still 1.3e-7 |
| LOW | digits are lost near an inclination of 180 deg | documented |
| LOW | 50 or 51 samples can give fewer than 4 knots | documented; it is an argument error already |
| LOW | "carried to 1e-6" was too good for single lines | corrected to a few 1e-6 |
| LOW | 911 MB allocated for a table of 5 Gyr | noted for the study script: one solution at a time |

### Not verified

- A complete archive (1.26 GB): only its first 33 Myr. Times of 1e9 years were tested by the review for rounding only.
- The other solutions; gate G2 of the study repeats the comparison on four of them.
- No GPU run.
