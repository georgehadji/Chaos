# Test plan: spin-precession

Suite: `test/spin-precession/runtests.jl`. Spec: `../../01-spec/output/spin-precession-spec.md`. Seed: `_config/numerics-defaults.toml`, key `seed`. Checkpoint waived (D149).

## Criterion to test

| Criterion | Test (testset) |
|-----------|----------------|
| 1 to 13 | "AC1" to "AC13", same number |
| 14 | "AC13" (rejected hash, reading of a small file); inclination with the real file at stage 04 |
| 15, 16, 17 | none (stage 04, `verify/spin-precession.jl`, `verify/spin-precession-oracle.py`) |

Regression values: benchmarks.md rows "Precession constant alpha of the Earth" and "Obliquity range without the Moon".

## Assumed API

Submodule Systems, exported through `Chaoslab`. Times in years, rates in rad/yr.

- `QuasiperiodicOrbit(T; zeta, z)`, each a tuple of vectors (rate in arcsec/yr, amplitude, phase in deg); fields `zeta_rate`, `zeta_amplitude`, `zeta_phase` in rad.
- `TabulatedOrbit(t0, dt, knots)` with knots `SVector(k, h, q, p)`; `la2010_orbit(path; sha256, every = 1)`; `la2004_orbit(T)`.
- `orbit_elements(orbit, t)` returns `SVector(k, h, q, p)`; `orbit_normal(orbit, t)` returns `(n, e^2)`.
- `SpinPrecession(T, orbit; moon, spin_ratio = 1)`, state `SVector(s1, s2, s3, t)`; `spin_start(flow, eps, psi, t)`.
- `precession_rate(flow, X, e2)`, `precession_potential(flow, X, e2)`, `spin_s0(e2)`, `spin_cosine`, `obliquity`, `precession_signal` of `(flow, state)`; `la2010_frame(T)` maps ecliptic J2000 to the frame of the files.
- Integration by the existing `advance_n` and `advance_to`.

## RED run, 2026-12-26

`julia --project -e 'using Test; @testset "spin-precession" begin include("test/spin-precession/runtests.jl") end'`: 13 testsets, 13 errors, each `UndefVarError` for a name of the API above; no parse error.

Change after the RED run (D150): the bound of criterion 3 is 1e-7. No other test was changed.

Additions after the review of stage 04: testset "review: rate, potential, frame, table ends" (values of Equation 4 computed outside Julia, dW/dX = T, pole of the frame, runs that end on a table knot, infinite time), and the axis test in "AC7". They found no wrong constant; the axis test covers the sign error found on the real file.

## Amendment D158 (stage 02, 2026-12-26)

Spec: `../../01-spec/output/spin-precession-spec.md`, Amendment D158. New file `test/spin-precession/sp_tangent.jl`, included by the suite. Seed: 20261012 + 158. The two tests that asked for an argument error of the tangent methods are removed.

### API fixed by the tests

| Name | Returns |
|------|---------|
| `drift_jacobian(flow, z, t)`, `kick_jacobian(flow, z, t)` | 4 x 4 derivative of the part, time column included; used by the existing `tangent_advance`, `tangent`, `inverse_tangent` and `propagate` |
| `spin_frame(flow, z)` | 4 x 2 matrix: two orthonormal deviations in the tangent plane, time component 0 (new exported name) |

### Criterion to test

| Criterion | Test (testset) |
|-----------|----------------|
| 18 | "AC18 one-step tangent": La2004 series and a spline table of it, two constant sets, six obliquities, four phases; both poles finite; element type kept |
| 19 | "AC19 fixed orbit" |
| 20 | "AC20 saddle and centres of one line": four pairs of constants and line rate, two inclinations; one saddle and three centres each |
| 21 | "AC21 plane, area, inverse": 20 random starts per constant set |
| 22 | "AC22 library indicators on a fixed orbit" |
| 23 | "AC23 start frame" |
| 24 | [real file] `verify/spin-precession.jl`, written at stage 04 |

Expected values: Equations 12, 16 and 17, written out in the tests, and central differences of the flow. The derivative of the rate is not taken from the module.

### RED log

17 errors, no failure, in the six new testsets: 16 `ArgumentError: SpinPrecession has no tangent dynamics`, 1 `UndefVarError: spin_frame`. The 14 older testsets pass (672 tests).

The tests were also run against a prototype outside the repository: 2384 of 2384 pass. With one deliberate mistake each time, the prototype fails:

| Mistake | Testsets that fail |
|---|---|
| derivative of the c2 term left out | 18, 19, 20, 22 |
| time column zero | 18 |
| wrong sign of the derivative of the rate | 18, 20 |
| derivative of the eccentricity left out | 18 |
| start frame off the tangent plane by 1e-9 | 21, 23 |

## Amendment D178 (stage 02, 2026-12-29)

Spec: `../../01-spec/output/spin-precession-spec.md`, Amendment D178. New file `test/spin-precession/sp_states.jl`, included by the suite. Seeds: 20261012 + 178 and + 179.

### Assumed API

| Name | Returns |
|------|---------|
| `orbit_from_state(r, v, mu)` | `SVector(k, h, q, p)` of the two-body orbit through the relative state |
| `refined_orbit(t0, dt, samples, m)` | `TabulatedOrbit` with `m` points per interval of the samples `SVector(k, h, q, p)`, 24 intervals shorter at each end |

### Criterion to test

| Criterion | Test (testset) |
|-----------|----------------|
| 25 | "AC25 elements from a state": 600 states built by three rotations, and the normal of the module against r x v |
| 26 | "AC26 the place on the orbit does not matter" |
| 27 | "AC27 refinement: constant, samples, ends": three values of m |
| 28 | "AC28 La2004 series from samples every 10 000 years" |
| 29 | "AC29 wrong input" |
| 30 | [real file] stage 04 |

### RED log

6 errors and 4 failures in the five new testsets, all from the missing names `orbit_from_state` and `refined_orbit` (the failures are `@test_throws` that meet the `UndefVarError`).

Against a prototype outside the repository all tests pass, and each deliberate mistake is found:

| Mistake | Testsets that fail |
|---|---|
| wrong sign of q | 25, 26 |
| pericentre measured in the ecliptic, not in the orbit plane | 25, 26 |
| mu off by 1e-9 | 25, 26 |
| window of 8 instead of 24 samples | 27, 29 |
| weights not divided by their sum | 27 |
| fine table shifted by one interval | 27, 28 |
| beta = 9 | 28 |

### After the RED run

Approved by the owner ("Yes, approve"), with beta = 12. One assertion was added in stage 04, from the review: AC29 also puts a non-finite value in the last sample, which enters no knot. The code of stage 03 accepted it; the old assertions could not see that.
