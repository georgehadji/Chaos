# Integration log: lyap-wolf

Milestone M6. Work on `main`, no pull request. Stage 05 of `workspaces/module-build`.

## Catalog

Row L15 flipped from `planned` to `verified (lambda_1 only)`: decision W1 of the spec leaves the exponents from areas and volumes out.

Evidence: `../../04-verify/output/lyap-wolf-verification.md`, accepted 2026-12-24 (owner: "Εγκρίνω, στάδιο 05"). Criteria 1 to 13 and D142a to D142d pass, criterion 14 is a report; no review finding is open.

## Commits

- `49c4d5a` stage 01: spec
- `f745e0e` stages 02 and 03: tests and code
- `51e62e7` stage 04: verification and amendment D142
- the commit that adds this log: stage 05

## Files

- Code: `src/TimeSeries/` (`TimeSeries.jl`, `wolf.jl`, `CONTEXT.md`)
- Tests, bench and verification: `test/lyap-wolf/runtests.jl`, `bench/lyap-wolf.jl`, `verify/lyap-wolf.jl`, `verify/lyap-wolf-oracle.py`
- Docs: `docs/src/api/timeseries.md`, `docs/src/index.md`, `CHANGELOG.md`
- Configuration: `_config/decision-log.md` (D142), `_config/catalogs/lyapunov.md`
- Stage outputs: `lyap-wolf-spec.md`, `lyap-wolf-test-plan.md`, `lyap-wolf-impl-notes.md`, `lyap-wolf-verification.md`, `lyap-wolf-finite-n.png`, `lyap-wolf-verify-log.txt`, this log

## Open

- The estimate depends strongly on k, E and d_max (criterion 14), and agreement between orbits does not show that it is right. Study p4 must preregister a grid of these parameters.
- Commit `f745e0e` holds the errors that D142 fixes; use `51e62e7` or later.
- Criterion 13 cannot be repeated from the repository alone: the program of the source is copyrighted and not included.
- The fixes of D142 had no second review.
