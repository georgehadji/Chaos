# Integration log: forced-pendulum

Milestone M7. Work on `main`, no pull request. Stage 05 of `workspaces/module-build`.

## Catalog

Row F7 flipped from `planned` to `verified (equations derived, the two sources not read, D167; no two-trajectory estimators on the period map, D169)`.

Evidence: `../../04-verify/output/forced-pendulum-verification.md`, criteria 1 to 19 pass, accepted by the owner on 2026-12-29 (D169).

## Commits

- `9a43bed`: stages 01 to 03, together with the code audit D168
- the commit that adds this log: stages 04 and 05

## Files

- Code: `src/Systems/` (`Systems.jl`, `flow_core.jl`, `forced_pendulum.jl`, `CONTEXT.md`), `src/Integrators/` (`Integrators.jl`, `period_map.jl`, `CONTEXT.md`)
- Tests, bench and verification: `test/forced-pendulum/` (`runtests.jl`, `fp_helpers.jl`, `fp_ac01_06.jl`, `fp_ac07_12.jl`, `fp_ac13_18.jl`, `fp_stage04.jl`), `bench/forced-pendulum.jl`, `verify/forced-pendulum.jl`, `verify/forced-pendulum-oracle.py`
- Docs: `docs/src/api/systems.md`, `docs/src/api/integrators.md`, `CHANGELOG.md`
- Configuration: `_config/decision-log.md` (D167, D169), `_config/catalogs/systems.md`
- Stage outputs: `forced-pendulum-spec.md`, `forced-pendulum-test-plan.md`, `forced-pendulum-impl-notes.md`, `forced-pendulum-verification.md`, `forced-pendulum-verify-log.txt`, `forced-pendulum-order.png`, `forced-pendulum-section.png`, this log

## Open

- The transport measure of research line R2 is decided at the spec of the transport metrics, because I is bounded in one layer (D167); `_config/research-question.md` does not define J.
