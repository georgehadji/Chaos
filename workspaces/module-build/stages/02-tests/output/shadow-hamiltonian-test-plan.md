# Test plan: shadow-hamiltonian

Status: approved at the stage 02 checkpoint, 2026-12-29, with the correction of criterion 4 (D171; owner: "Εγκρίνω τα tests με τη διόρθωση του κριτηρίου 4").

Suite: `test/shadow-hamiltonian/` (`runtests.jl`, `sh_helpers.jl`, `sh_ac01_05.jl`, `sh_ac06_10.jl`, `sh_ac11_16.jl`). Spec: `../../01-spec/output/shadow-hamiltonian-spec.md` (D170). Seeds: 20261012 + 50000 .. 50999, testset AC<n> uses 40 n + sub. The only numbers from the literature are the corrector coefficients of LaskarRobutel2001 Table II, which the library already holds, and Equation 7 of the spec.

## API fixed by the tests

New module Shadow, exported through `Chaoslab`.

| Name | Meaning |
|------|---------|
| `shadow_coefficients(m)`, `shadow_coefficients(c, d; corrector = 0)` | the nine numbers `(n, b, w, c1, c2, e1, e2, e3, e4)` of Equation 6 as a named tuple, for a table or corrected method of order at most 4, or for drift and kick weights of any number type (exact for rationals); `corrector` is kappa of Equation 8. `ArgumentError` for order 6 and higher and for Gauss |
| `shadow_functions(flow, z)` | the nine functions `(N1, B1, W, C1, C2, E1, E2, E3, E4)` of Equation 4 for `ForcedPendulum`, `Pendulum` and `HarmonicOscillator` |
| `invariant_part(m)` | `(power, beta, g2, g3)` of Equation 9; numbers that do not apply to the order are 0 |
| `ModifiedHamiltonian(m, flow, h; power = 4)` | method, flow, step and truncation, isbits; `ArgumentError` for another flow, a power outside 0 to 4, a step that is not finite, or different element types |
| `shadow_correction(S, z)`, `modified_hamiltonian(S, z)` | delta H, and H + delta H |
| `effective_flow(m, flow, h)` | the separable flow K + V + h^2 beta W; `ArgumentError` unless m has order 2 |
| `energy_deviation(S, z, n)` | `(largest, last)` of the absolute change of the modified Hamiltonian at the ends of n >= 1 steps; NaN for a non-finite orbit |

Changes that stage 03 needs in verified modules: `PeriodMap` accepts the effective system of a `ForcedPendulum` (spec, Algorithm 4); its results for `ForcedPendulum` keep their bits. The type of the effective system belongs in Systems, so that no import points upward.

## Criterion to test

| Criterion | Test (testset) | Note |
|-----------|----------------|------|
| 1 | "AC1" | rational, binary64, double-double |
| 2 | "AC2" | all 20 entries |
| 3 | "AC3 functions", "AC3 action" | reference: nested automatic differentiation in 256 bits for the three systems; the symbolic oracle O7 at stage 04 |
| 4 | "AC4" | 51 methods in binary64 and 256 bits, also invariant I7; bound corrected, see below |
| 5 to 8 | "AC5" to "AC8" | |
| 9, 10 | "AC9, AC10", "AC9 the deviation" | the second compares with a loop written in the test |
| 11 | "AC11" | the six identities follow from the operator table, tested in "AC3 action" |
| 12 | "AC12" | uses existing functions only, so it passes before stage 03 |
| 13 | "AC13 period map", "AC13 separable flow" | reference: the order-10 table with 40 steps |
| 14, 15 | "AC14", "AC15" | |
| 16 | "AC16 symmetries", "AC16 allocation" | also invariants I4 and I5; runs with 1, 2 and 4 threads and the GPU are stage 04 |

Added at stage 04 (D172): criterion 17, "AC17 tables that are not what they declare"; 2720 tests with it.

## Correction of criterion 4 (D171)

The spec bounded the residues by 10^(1 - d). Two facts found with the tests needed a change to 10^(2 - d), with d = 36 for the corrected methods.

- The corrector constants of Table II have 36 decimals. The metadata of the corrected methods report the 40 digits of the base table, and a comment in the source says 40. Largest residue: 9.1e-37, SABAC6.
- ABA864 has a residue of 1.2e-39 at 40 digits, because rounded constants add over seven stages.

## Check of the tests

The suite was run on a throwaway implementation of the API (session scratchpad, not library code): 2612 tests pass in 17 s. Twelve variants with one error each all fail, with 3 to 329 failed tests: wrong sign in the operator table (two variants), wrong sign of a third derivative, missing scale of the pendulum amplitude, wrong sign of the corrector, truncation ignored, wrong g2, wrong phase rate, last instead of largest deviation, order 6 accepted, beta wrong by 2 percent, missing division by the word length.

## RED run, 2026-12-29

`julia --check-bounds=yes` on the suite alone, with the library as it is: 19 testsets, 37 errors, 0 failures, 4 passes (AC12). Every error is an `UndefVarError` of a new name: 23 `shadow_coefficients`, 7 `ModifiedHamiltonian`, 3 `effective_flow`, 2 `energy_deviation`, 2 `shadow_functions`. No parse error, no error inside a helper. The full package suite was not run.

The files are registered by existing (`test/runtests.jl`), so they are not pushed before the code of stage 03 (D166).
