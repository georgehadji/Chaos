# Integration log: spin-precession

Milestone M7, started before M6 closes (D149). Work on `main`, no pull request. Stage 05 of `workspaces/module-build`.

## Catalog

Row F8 flipped from `planned` to `verified (check against La90 replaced by printed values and a second code, D149)`.

Evidence: `../../04-verify/output/spin-precession-verification.md`. Criteria 1 to 17 pass, criteria 3, 15 and 17 as amended after the first run (D150, D151). The owner waived the checkpoints (D149) and accepted the report afterwards, on 2026-12-26 (D156).

## Commits

- `03170c6`: stages 01 to 04, catalog row, changelog
- the commit that adds this log: stage 05, with the frozen preregistration of the study `moon-obliquity`

## Files

- Code: `src/Systems/` (`Systems.jl`, `orbit_forcing.jl`, `spin_precession.jl`, `CONTEXT.md`)
- Tests, bench and verification: `test/spin-precession/runtests.jl`, `bench/spin-precession.jl`, `verify/spin-precession.jl`, `verify/spin-precession-oracle.py`
- Docs: `docs/src/api/systems.md`, `CHANGELOG.md`
- Configuration: `_config/decision-log.md` (D149 to D151), `_config/catalogs/systems.md`
- Stage outputs: `spin-precession-spec.md`, `spin-precession-test-plan.md`, `spin-precession-impl-notes.md`, `spin-precession-verification.md`, `spin-precession-step.png`, `spin-precession-verify-log.txt`, this log

## Open

- La90 has not been downloaded. If the owner asks for it, criteria 15 and 16 can be repeated on the orbit of the letter.
- Nothing else. The tangent dynamics came with Amendment D158, below.

## Amendment D158: tangent dynamics

Row F8 now says that the tangent dynamics is verified. Evidence: criteria 18 to 24 in the verification report, all PASS. The checkpoints of stages 04 and 05 were waived (D159).

- `89e0b44` stage 01, `8673262` stage 02, the commit that adds this section: stages 03 to 05.
- Files: `src/Systems/` (`Systems.jl`, `orbit_forcing.jl`, `spin_precession.jl`, `CONTEXT.md`), `test/spin-precession/` (`runtests.jl`, `sp_tangent.jl`), `bench/spin-precession.jl`, `verify/spin-precession-tangent.jl`, `docs/src/api/systems.md`, `CHANGELOG.md`, `_config/decision-log.md` (D158, D159), `_config/catalogs/systems.md`, and the stage outputs of this module.

## Amendment D178: orbits from N-body states

Row F8 stays verified and names the amendment. Evidence: criteria 25 to 30 in the verification report, all PASS, accepted by the owner ("Accept and push").

- One commit, the one that adds this section: stages 01 to 05, with the drafts of the study `moonless-obliquity-gyr` and of its literature search.
- Files: `src/Systems/` (`Systems.jl`, `orbit_forcing.jl`, `CONTEXT.md`), `test/spin-precession/` (`runtests.jl`, `sp_states.jl`), `verify/spin-precession-states.jl`, `verify/moonless-obliquity-gyr-archive.jl`, `verify/moonless-obliquity-gyr-nbody.py`, `verify/moonless-obliquity-gyr-download.py`, `docs/src/api/systems.md`, `CHANGELOG.md`, `_config/decision-log.md` (D178), `_config/research-ideas.md`, `_config/catalogs/systems.md`, and the stage outputs of this module.
