# Integration log: embedding

Milestone M6. Work on `main`, no pull request. Stage 05 of `workspaces/module-build`.

## Catalog

No row flipped: `embedding` is a supporting module, and rows L15 to L18 stay `planned` until their own modules are verified. The sentence on delay embedding in `_config/catalogs/lyapunov.md` now gives the state of the module: verified, with two open parts named.

Evidence: `../../04-verify/output/embedding-verification.md`, accepted 2026-12-24 (owner: "Εγκρίνω, στάδιο 05"). Criteria 1 to 12 and D141a to D141d pass, criterion 13 is a report; no review finding is open.

## Commits

- `213e975` stage 01: spec
- `0cddbbb` stages 02 and 03: tests and code
- `bf95f6d` stage 04: verification and amendment D141
- the commit that adds this log: stage 05

## Files

- Code: `src/TimeSeries/` (`TimeSeries.jl`, `embedding.jl`, `CONTEXT.md`), `src/Chaoslab.jl`
- Tests, bench and verification: `test/embedding/runtests.jl`, `bench/embedding.jl`, `verify/embedding.jl`, `verify/embedding-oracle.py`
- Docs: `docs/make.jl`, `docs/src/api.md`, `docs/src/api/timeseries.md`, `docs/src/index.md`, `CHANGELOG.md`
- Configuration: `_config/decision-log.md` (D141), `_config/catalogs/lyapunov.md`
- Stage outputs: `embedding-spec.md`, `embedding-test-plan.md`, `embedding-impl-notes.md`, `embedding-verification.md`, `embedding-finite-n.png`, `embedding-verify-log.txt`, this log

## Open

- The spec has not been checked against the original papers (decision P2 of the spec); their texts are not on disk.
- Commit `0cddbbb` holds the errors that D141 fixes; use `bf95f6d` or later.
- CI of `0cddbbb` and `bf95f6d` had not finished when this log was written.
- Direct search with cost L^2: a tree search when a study needs series well above 10^4 samples.
