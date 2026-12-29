# Integration log: shadow-hamiltonian

Milestone M7. Work on `main`, no pull request. Stage 05 of `workspaces/module-build`.

## Catalog

Section F2 of `_config/catalogs/integrators.md` has no row; it now has a status line: verified (methods of order at most 4, terms through h^4; F7, F4 and harmonic oscillator; the two origin sources not read; D170 to D172).

Evidence: `../../04-verify/output/shadow-hamiltonian-verification.md`, criteria 1 to 17 pass, accepted by the owner on 2026-12-29 (D172).

## Commits

- the commit that adds this log: stages 01 to 05

## Files

- Code: `src/Shadow/` (`Shadow.jl`, `coefficients.jl`, `functions.jl`, `modified.jl`, `CONTEXT.md`), `src/Systems/` (`effective_flow.jl`, `Systems.jl`, `forced_pendulum.jl`, `CONTEXT.md`), `src/Integrators/` (`Integrators.jl`, `period_map.jl`, `CONTEXT.md`), `src/Chaoslab.jl`
- Tests, bench and verification: `test/shadow-hamiltonian/` (`runtests.jl`, `sh_helpers.jl`, `sh_ac01_05.jl`, `sh_ac06_10.jl`, `sh_ac11_16.jl`), `bench/shadow-hamiltonian.jl`, `verify/shadow-hamiltonian.jl`, `verify/shadow-hamiltonian-oracle.py`
- Docs: `docs/make.jl`, `docs/src/api.md`, `docs/src/index.md`, `docs/src/api/shadow.md`, `CHANGELOG.md`
- Configuration: `_config/decision-log.md` (D170 to D172), `_config/research-question.md` (R2, comparison of arms), `_config/architecture.md`, `_config/catalogs/integrators.md`, `_config/bibliography/integrators.md`
- Stage outputs: `shadow-hamiltonian-spec.md`, `shadow-hamiltonian-test-plan.md`, `shadow-hamiltonian-impl-notes.md`, `shadow-hamiltonian-verification.md`, `shadow-hamiltonian-verify-log.txt`, `shadow-hamiltonian-order.png`, this log; amendment D172 of `forced-pendulum-spec.md`

## Open

- `table_digits` reports 40 digits for the corrected methods SABAC and SBABC, and a comment in `src/Integrators/tables_near.jl` says the same; their corrector constants have 36 decimals. No effect in binary64 and double-double.
- `_config/research-question.md` (R2) does not define J; it is decided at the spec of the transport metrics (D167).
