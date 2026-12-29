# Implementation notes: spin-precession

Spec: `../../01-spec/output/spin-precession-spec.md` with Amendments D150, D151. Tests: `test/spin-precession/runtests.jl`.

## Files

- New: `src/Systems/orbit_forcing.jl` (orbit from a table or a series, files of La2010, frame), `src/Systems/spin_precession.jl` (flow, starts, obliquity, signal), `bench/spin-precession.jl`.
- Edited: `src/Systems/Systems.jl` (includes, exports), `src/Systems/CONTEXT.md`.
- No new dependency (SHA was one already). Integrators is unchanged: `advance_n` and `advance_to` run the flow with the existing PEFRL and Gauss methods.

## Design

- The flow supplies `drift` (time), `kick` (exact rotation) and `vector_field`. It has no `hamiltonian`, because the orbit moves and no energy is conserved.
- The orbit stays in the frame of its file; only the start is rotated. The dynamics does not depend on the frame.
- A time up to 1e-6 of a knot spacing outside the table is accepted: a run that sums its steps ends up to 2e-5 years beside the last knot.

## Changes to the tests after stage 02

- Criterion 3: bound (D150).
- Frame: one assertion on the first axis, after the real file showed a wrong sign of the pole of the equator in `la2010_frame` (inclination 3.15 deg instead of 0). The first tests checked only that the matrix is a rotation.
- One testset added after the review of stage 04.

## Limits

- The lunar torque acts about the orbit normal of the Earth, as in the letter. No tides.
- No GPU kernel. Tangent dynamics: Amendment D158 below. `QuasiperiodicOrbit` in Double64 keeps the rounding of the Float64 numbers it is given.

## Checks

| Check | Result |
|-------|--------|
| Suite of the module | 674 of 674, with `--check-bounds=yes` |
| Coverage | `orbit_forcing.jl` 65 of 65 lines, `spin_precession.jl` 34 of 34 (before the two error methods, which are tested) |
| Documentation build | passes into a scratch folder |
| Aqua, JET, layering | 12 and 2 pass, after one fix: JET found that a tangent method on this flow ended in a missing method; `drift_jacobian` and `kick_jacobian` now raise an argument error |
| All other suites | five parallel parts with `--check-bounds=yes`: 1 440 099 pass, 0 fail, 12 broken (marked so in the existing tests), longest part 16 min. They ran before the JET fix, which adds two methods for the new type only; `integrator-catalog` was run again after it. The suite `lyap-eckmann-ruelle` was left out: its module is in stage 02 and its tests fail by design |

## Performance

206 ns per step of PEFRL on a table, 1.36 microseconds on the series of La2004 (`bench/spin-precession.jl`, indicative).

## Amendment D158: tangent dynamics

Files: `spin_precession.jl` (`_rate_slopes`, `drift_jacobian`, `kick_jacobian`, `spin_frame`), `orbit_forcing.jl` (`orbit_rates`, `_segment`, `_normal_rates`), exports in `Systems.jl`, `src/Systems/CONTEXT.md`, `docs/src/api/systems.md`, `bench/spin-precession.jl`. New: `test/spin-precession/sp_tangent.jl` (stage 02), `verify/spin-precession-tangent.jl`.

- The step of Integrators (`tangent_advance`) composes the parts; nothing changed there. The indicators FLI, MEGNO and SALI run as they are.
- `orbit_elements` of the table now shares the search of the interval with `orbit_rates`. The values are the same bit for bit (review of stage 04).
- `runtests.jl`: the two assertions for the argument error are gone and `sp_tangent.jl` is included, as Amendment D158 says. The test file has not changed since stage 02.

| Check | Result |
|-------|--------|
| Suite of the module | 2384 of 2384, with `--check-bounds=yes` |
| Coverage | `orbit_forcing.jl` 74 of 74 lines, `spin_precession.jl` 49 of 49 |
| Aqua, JET, layering | 12 and 2 pass |
| All other suites | five parallel parts with `--check-bounds=yes`: 1 442 498 pass, 0 fail, 12 broken (marked so in the existing tests), longest part 18 min. `lyap-eckmann-ruelle` was left out: another run is building it |
| Documentation build | passes into a scratch folder |

Performance (`bench/spin-precession.jl`, indicative): one tangent step with two deviations takes 0.46 microseconds on a table and 4.7 on the series.

Limits: the start frame must come from `spin_frame`. The random start frame of the library has a component in time that never decays; on 36 to 72 Myr before present it changed FLI by 0.08 to 0.85 and the mean MEGNO by up to 0.015 on six orbits. A tangent step in Double64 on a table allocates, as the plain step already did.

## Amendment D178: orbits from N-body states

Files: `orbit_forcing.jl` (`orbit_from_state`, `refined_orbit`, `_kaiser_sinc`), exports in `Systems.jl`, `src/Systems/CONTEXT.md`, `docs/src/api/systems.md`. For stage 04 and the study, outside the library: `verify/spin-precession-states.jl`, `verify/moonless-obliquity-gyr-archive.jl` (reader), `verify/moonless-obliquity-gyr-nbody.py` (own integration). No existing function changed.

- The Bessel function of the window is a series of 60 terms in the module: no package for it is among the dependencies.
- The time stored in the archives is a sum of rounded steps and drifts. The reader counts steps instead.

| Check | Result |
|-------|--------|
| Suite of the module | 3613 of 3613, with `--check-bounds=yes` |
| Coverage | `orbit_forcing.jl` 91 of 91 lines, `spin_precession.jl` 51 of 51 |
| Aqua, JET, layering | 12 and 2 pass |
| All other suites | 32 suites with `--check-bounds=yes`: 1 453 806 pass, 0 fail, 12 broken (marked so in the existing tests), longest 13 min. They ran before the fixes of the review, which touch only the two new functions |
| Documentation build | passes into a scratch folder |

Performance: a table of 5 Gyr (500 000 samples, ten knots each) takes 0.4 s, allocates 911 MB and keeps 305 MB. A study should build one, use it and drop it. No bench entry: the refinement runs once per solution.

Limits: `orbit_from_state` loses digits within 1e-3 rad of an inclination of 180 deg. Float32 does not resolve knots of 1000 years at times of 1e9 years.
