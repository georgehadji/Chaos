# Implementation notes: shadow-hamiltonian

Spec: `../../01-spec/output/shadow-hamiltonian-spec.md` (D170, D171). Test plan: `../../02-tests/output/shadow-hamiltonian-test-plan.md`. Date: 2026-12-29.

## Files

| File | Change |
|------|--------|
| `src/Shadow/Shadow.jl`, `coefficients.jl`, `functions.jl`, `modified.jl`, `CONTEXT.md` | new layer module |
| `src/Systems/effective_flow.jl` | new: `EffectiveFlow`, the type behind `effective_flow` (not exported) |
| `src/Integrators/period_map.jl` | `PeriodMap` accepts the effective system of a `ForcedPendulum`; the type of the flow is a third type parameter |
| `src/Systems/forced_pendulum.jl` | one internal accessor of the forcing frequency |
| `bench/shadow-hamiltonian.jl`, `docs/src/api/shadow.md` | new |
| `src/Chaoslab.jl`, `Systems.jl`, `Integrators.jl`, two `CONTEXT.md`, `docs/make.jl`, `docs/src/api.md`, `docs/src/index.md` | includes, exports, text |

## Deviations from the spec and choices

1. Algorithm 3 of the spec finds the leading power from the size of the coefficients. The code takes the declared order of the method instead; criterion 4 tests that the terms below it vanish for all 51 methods. A method of order above 4 is refused.
2. Algorithm 2 names three cosines. The code expands cos(q + phi) and cos(q - phi) in the sines and cosines of q and phi, so a value needs two sines and two cosines.
3. The corrector pair of a flow leaves out the perturbation scale (integrator-catalog). `EffectiveFlow` puts it back, so W is the double bracket of the actual potential. This matters for `Pendulum(eps)` with eps other than 1.
4. The deviation along an orbit is a serial function for one orbit. The value is isbits and allocates nothing, so a kernel or a reducer can use it; none is built, because no study asks for it yet.
5. Integer weights are computed as fractions. Large fractions raise an overflow error, never a wrong number.
6. No logarithm is accumulated and no `@fastmath` is used.

## Runs

| Run | Result |
|-----|--------|
| New suite (`--check-bounds=yes`) | 2612 pass, 0 fail, 17 s |
| Aqua, JET, layering | pass; JET first reported 4 possible errors from an untyped number type, fixed with a typed inner function |
| `PeriodMap` on `ForcedPendulum` against the committed code | equal bit for bit: map, inverse, both Jacobians, four methods, binary64 and double-double, 200 periods on 4 settings |
| Every suite of the package, one process each, six at a time, 2 threads | 35 log files, all exit 0; 1456094 pass, 0 fail, 0 error, 12 broken (known: gali 8, integrator-catalog 2, tangent-core 1, weighted-birkhoff 1) |
| Coverage of the new and changed files | 122 of 122 lines |
| Documentation build | exit 0 |

The suites ran in an environment resolved from `Project.toml`, not with the committed manifest (JET needs a newer PrecompileTools than the manifest holds).

## Performance (`bench/shadow-hamiltonian.jl`, binary64, medians, other runs on the machine)

| Entry | Time | Allocations |
|-------|------|-------------|
| Coefficients of leapfrog, of SABAC10 | 79 us, 240 us | 2504, 3396 (once per method) |
| H, modified H | 5 ns, 23 ns | 0 |
| Leapfrog step, on the effective system | 74 ns, 91 ns | 0 |
| Deviation over 100 steps | 11.5 us | 0 |

## Known limits

- A new flow needs its nine functions; only `ForcedPendulum`, `Pendulum` and `HarmonicOscillator` have them.
- The corrected methods do not run on an effective system.
- `table_digits` reports 40 digits for the corrected methods, but their corrector constants have 36 decimals; a comment in `src/Integrators/tables_near.jl` says the same. Not changed here: metadata of a verified module, without effect in binary64 and double-double.
- Not run: the symbolic oracle O7, 1, 2 and 4 threads, GPU. All are stage 04.

## Audit

| Check | Result |
|-------|--------|
| GREEN | pass: the new suite and every earlier module |
| Quality | pass: Aqua, JET, layering, coverage |
| Size | pass: longest function 14 lines, longest file 104 lines |
| Tests untouched | pass: no edit since the checkpoint of stage 02 |
| Numerics | pass |

Changes at stage 04 (2026-12-29), after this stage: `shadow_coefficients` refuses weights that do not sum to 1, `invariant_part` refuses a table with terms below its declared order, and one testset was added (2720 tests). Reasons: `../../04-verify/output/shadow-hamiltonian-verification.md`, section "Independent review".
