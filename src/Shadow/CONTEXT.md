# Shadow

The modified (shadow) Hamiltonian H_h of the splitting methods, through h^4 (catalog `_config/catalogs/integrators.md`, section F2; research line R2). Plain functions; imports Systems and Integrators. Built by the shadow-hamiltonian run.

Spec: `workspaces/module-build/stages/01-spec/output/shadow-hamiltonian-spec.md` (D170 to D172; equation numbers in the code are its numbers). Tests `test/shadow-hamiltonian/`, plan `stages/02-tests/output/shadow-hamiltonian-test-plan.md`, notes `stages/03-implement/output/shadow-hamiltonian-impl-notes.md`.

## Files

| File | Holds |
|------|-------|
| `Shadow.jl` | module and exports |
| `coefficients.jl` | product and logarithm in words of two letters, the table of Equation 5, `shadow_coefficients`, `invariant_part` |
| `functions.jl` | the nine functions of Equation 4 for `ForcedPendulum`, `Pendulum`, `HarmonicOscillator` |
| `modified.jl` | `ModifiedHamiltonian` and its readers, `effective_flow` (its type `EffectiveFlow` is in Systems, because the period map accepts it) |

## Exports

| Name | What it does |
|------|--------------|
| `shadow_coefficients(m)`, `shadow_coefficients(c, d; corrector)` | the nine numbers of a method, or of weights of any number type (exact for rationals) |
| `invariant_part(m)` | leading power and the coefficients `beta` or `(g2, g3)` of the part that can change transport |
| `shadow_functions(flow, z)` | the nine functions at a state |
| `ModifiedHamiltonian(m, flow, h; power)` | method, flow, step and truncation; isbits |
| `shadow_correction(S, z)`, `modified_hamiltonian(S, z)` | H_h - H, formed without H; and H_h |
| `energy_deviation(S, z, n)` | largest and last change of H_h over n steps |
| `effective_flow(m, flow, h)` | K + V + h^2 beta W, for methods of order 2 |

## Rules a caller can rely on

| Rule | Where |
|------|-------|
| Kinetic part quadratic in p, methods of order at most 4, power at most 4; anything else is an `ArgumentError`, never a zero | `shadow_coefficients`, `ModifiedHamiltonian` |
| Weights that do not sum to 1, or terms below the declared order, are an `ArgumentError` | `shadow_coefficients`, `invariant_part` |
| The truncated H_h changes by O(h^(m + 3)) per step for an even truncation m of a palindromic method; it is not an exact invariant | spec I6, criteria 6 to 9 |
| H_h is defined at the ends of complete steps only | `energy_deviation` |
| Compare methods through `invariant_part`: the two leapfrogs have different H_h and equal exponents | spec Equation 9, criterion 12 |
| Method and flow have one element type; values allocate nothing; a non-finite state gives a non-finite value | criterion 16 |

## Limits

A new flow needs a method of `shadow_functions` and `_flow_type`. No vector field of H_h, no term beyond h^4, no Gauss or Tao method. The corrected methods do not run on an effective flow.
