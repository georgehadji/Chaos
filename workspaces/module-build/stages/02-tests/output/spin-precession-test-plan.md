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
