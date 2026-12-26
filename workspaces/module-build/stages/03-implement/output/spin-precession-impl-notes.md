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
- No tangent dynamics, no GPU kernel. `QuasiperiodicOrbit` in Double64 keeps the rounding of the Float64 numbers it is given.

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
