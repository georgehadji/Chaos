# Implementation notes: forced-pendulum

Spec: `../../01-spec/output/forced-pendulum-spec.md` (D167). Test plan: `../../02-tests/output/forced-pendulum-test-plan.md`. Date: 2026-12-28.

## Files

| File | Change |
|------|--------|
| `src/Systems/forced_pendulum.jl` | new: `ForcedPendulum`, `relative_energy`, `energy_start` |
| `src/Integrators/period_map.jl` | new: `PeriodMap` |
| `src/Systems/flow_core.jl` | the kinetic part of a separable flow may differ from the half square of p |
| `bench/forced-pendulum.jl` | new |
| `src/Systems/Systems.jl`, `src/Integrators/Integrators.jl`, both `CONTEXT.md`, `docs/src/api/` | includes, exports, text |

## Deviations from the spec and choices

1. The spec expected this flow to supply its own drift, drift Jacobian and vector field. Instead the shared code asks the flow for the velocity dK/dp and its Jacobian; the default is p and the identity. Two short methods replace six. `CountingFlow` passes them on, so it also counts correctly on this flow (checked for PEFRL and SABAC2: same state bit for bit, counts as expected). With separate drifts it would have used q += t p without an error.
2. The other flows run the same arithmetic as before; their suites pass unchanged.
3. The velocity is written with a zero of the state's number type added to omega. Without it the Taylor reference fails, because a constant becomes a polynomial of order 0. The package suite cannot see this (no TaylorIntegration there): stage 04 covers it.
4. The Jacobian of the period map carries two columns, not four. The test compares it bit for bit with the block of the 4 x 4 frame.
5. `energy_start` also returns `:nonfinite` when the momentum overflows. A start on the border (p = 0) is accepted.
6. A count of turns that reaches `maxintfloat` gives an all-NaN state, the rule of the wrapped maps (D28).
7. No logarithm is accumulated here, so no compensated sum is needed. No `@fastmath`.

## Runs

| Run | Result |
|-----|--------|
| New suite (`--check-bounds=yes`) | 117 pass, 0 fail, 13 s |
| Every suite of the package with Aqua, JET and layering, one process each, six at a time, 2 threads | 34 log files, all exit 0; 0 fail, 0 error, 12 broken (known: gali 8, integrator-catalog 2, tangent-core 1, weighted-birkhoff 1); 10 min 49 s |
| Coverage of the new files | `forced_pendulum.jl` 26 of 26 lines, `period_map.jl` 18 of 18 |
| Beyond the suite | orders with the Taylor reference: Gauss s = 3 6.00, implicit midpoint 2.00; KahanLi8 with compensated sums 7.2e-16; period map with Gauss s = 3 agrees with KahanLi8 to 6.1e-15 |

The suites ran in an environment resolved from `Project.toml`, not with the committed manifest (JET needs a newer PrecompileTools than the manifest holds): StaticArrays 1.9.26, DoubleFloats 1.12.0, KernelAbstractions 0.9.48.

## Performance (`bench/forced-pendulum.jl`, medians, other runs on the machine)

| Entry | PEFRL | KahanLi8 | Allocations |
|-------|-------|----------|-------------|
| Step | 0.2 us | 0.7 us | 0 |
| Tangent step, 4 columns | 0.3 us | 1.1 us | 0 |
| Period map, 100 steps | 16.7 us | 57.1 us | 0 |
| Its Jacobian | 26.0 us | 86.8 us | 0 |

## Known limits

- `PeriodMap` is for `ForcedPendulum` only.
- Not run: GPU, 1, 2 and 4 threads, SciPy (criterion 17), the Taylor reference on criteria 3 and 6. All are stage 04.

## Audit

| Check | Result |
|-------|--------|
| GREEN | pass |
| Quality | pass: Aqua, JET, layering, coverage |
| Size | pass: longest function 11 lines, longest file 80 lines |
| Tests untouched | pass: no edit since the checkpoint of stage 02 |
| Numerics | pass |

Amendment D168 (2026-12-28), after this stage: `PeriodMap` has a method of `tangent_forward` that returns the Jacobian and the end state of one integration; equal bits, criterion D168a of `tangent-core-spec.md`.

## Changes at stage 04 (2026-12-29)

After the independent review (`../../04-verify/output/forced-pendulum-verification.md`), with tests in `test/forced-pendulum/fp_stage04.jl`:

1. `forward` and `inverse` of `PeriodMap` call `advance` once per step. `advance_n` merges the kicks of consecutive steps, so for methods that start and end with a kick the orbit of `forward` differed in the last bits from the orbit of `tangent_forward`. For such methods a period now costs one more force evaluation per step; the bits of the other methods are unchanged.
2. `PeriodMap` refuses a phase beyond one turn, a phase that is not finite in the element type, and a step of 0 or infinity.
3. A state of another element type than the flow is a `MethodError`; before, it was converted silently or failed in one of the two paths.
4. `energy_start` includes the element type of the flow in the type of the start.

More known limits: no separation rule for the two-trajectory estimators; `inverse` and `inverse_tangent` of a table that is not palindromic build the adjoint table in each call and allocate; the tangent of a Gauss method allocates (shared code of the catalog).
