# Test plan: forced-pendulum

Status: approved at the stage 02 checkpoint, 2026-12-28 (owner: "Εγκρίνω τα tests").

Suite: `test/forced-pendulum/` (`runtests.jl`, `fp_helpers.jl`, `fp_ac01_06.jl`, `fp_ac07_12.jl`, `fp_ac13_18.jl`). Spec: `../../01-spec/output/forced-pendulum-spec.md` (D167). Seeds: 20261012 + 49000 .. 49999, testset AC<n> uses 40 n + sub. No regression value from the literature is used.

## API fixed by the tests

Systems, exported through `Chaoslab`. State `SVector(q, phi, p, I)`.

| Name | Meaning |
|------|---------|
| `ForcedPendulum(omega, eps)` | the flow, a separable flow of dimension 4; `ArgumentError` unless omega is finite and positive and 0 <= eps < 1. Existing functions get methods: `hamiltonian`, `force`, `force_jacobian`, `corrector_force`, `corrector_hessian`, `drift`, `drift_increment`, `drift_jacobian`, `hamiltonian_gradient`, `vector_field`, `vector_field_jacobian`; `kick` and its companions are the shared ones |
| `relative_energy(flow, z)` | w of Equation 7, second form (new name) |
| `energy_start(flow, w, q, phi; branch = 1)` | `(z, status)` as for F3: `:ok`, `(nothing, :outside)`, `(nothing, :nonfinite)`; `branch` is the sign of p, 1 or -1, else `ArgumentError` |

Integrators.

| Name | Meaning |
|------|---------|
| `PeriodMap(m, flow, phi0, N)` | the period map as an `AbstractMap` of dimension 2 with state `SVector(q, p, turns, I)`, q in [0, 2 pi) (new name). `forward`, `inverse`, `tangent` (2 x 2), `inverse_tangent`; isbits. `ArgumentError` for N < 1 or a non-finite phi0. The estimators of the library run on it through `propagate`, as on the wrapped standard map |

Algorithm 5 of the spec asks for a status with a non-finite state. For a single step this is the non-finite state itself; for a run it is the existing `NumericalHealthError` of `propagate`.

## Criterion to test

| Criterion | Test (testset) | Note |
|-----------|----------------|------|
| 1 | "AC1" | reference: automatic differentiation in 256 bits; also the gradient and the value of H |
| 2 | "AC2" | also increments, Jacobians of the parts, vector field and its Jacobian |
| 3 | "AC3" | package reference: order-10 table in double-double; the Taylor reference O1 at stage 04 |
| 4 | "AC4" | |
| 5 | "AC5" | |
| 6 | "AC6" | reference as for criterion 3, without the reset; also I and the count of turns in both directions |
| 7 | "AC7 Jacobian", "AC7 inverse" | the inverse map is an addition, asked by the map protocol |
| 8 | "AC8" | three methods, three values of N; the reset |
| 9, 10, 11, 12 | "AC9" to "AC12", same number | |
| 13 | "AC13" | |
| 14 | "AC14" | also relative accuracy of w beside the saddle |
| 15, 16 | "AC15, AC16" | full size, 10^5 periods |
| 17 | none (stage 04) | SciPy, DOP853, `verify/` |
| 18 | "AC18" (two testsets) | chunk sizes 1, 7 and 24; the runs with 1, 2 and 4 threads and the GPU are stage 04 |

## Check of the tests

The suite was run on a throwaway implementation of the API (session scratchpad, not library code): 117 tests pass in 10 s. Eight variants with one error each all fail: direct form of w, wrong sign of the turn count, one step missing in the Jacobian, forward step in the inverse, eps = 1 accepted, branch ignored, I reset, phi0 ignored. Three errors of the tests were found this way and corrected before the RED run: the frame size of one `propagate` call, the size expected for the largest exponent in the last testset (now above 0.1 per period, a regular orbit gives about 0.03), and one point of "AC14" that lay on w = 0.

## RED run, 2026-12-28

`julia --project=verify --check-bounds=yes` on the suite alone, with the library as it is: 18 testsets, 26 errors, 0 failures, 0 passes. Every error is `UndefVarError`: 14 for `ForcedPendulum`, 12 for `PeriodMap`. No parse error, no error inside a helper. The full package suite was not run.

The files are registered by existing (`test/runtests.jl`), so they are not pushed before the code of stage 03 (D166).

## Added at stage 04 (D169)

`fp_stage04.jl`, three testsets, for criterion 19 and the findings of the review: one orbit from `forward` and `tangent_forward` with six methods, arguments of the period map, element type of a start. The suite has 374 tests with them.
