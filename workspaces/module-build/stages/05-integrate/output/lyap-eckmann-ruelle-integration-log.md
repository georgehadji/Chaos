# Integration log: lyap-eckmann-ruelle

Milestone M6. Work on `main`, no pull request. Stage 05 of `workspaces/module-build`.

## Catalog

Row L16 flipped from `planned` to `verified`.

Evidence: `../../04-verify/output/lyap-eckmann-ruelle-verification.md`, accepted 2026-12-26. Criteria 1 to 13, 15 and 17 pass, criterion 14 passes as amended by D163 after its results were known, criterion 16 is a report. No CRITICAL or HIGH review finding is open.

## Commits

- `5093729` stage 01: spec
- `cff0fab` stage 02: tests and amendment D145
- `3acb509` stages 03 and 04: code, verification and amendment D163
- the commit that adds this log: stage 05

## Files

- Code: `src/TimeSeries/` (`TimeSeries.jl`, `eckmann_ruelle.jl`, `CONTEXT.md`)
- Tests, bench and verification: `test/lyap-eckmann-ruelle/runtests.jl`, `bench/lyap-eckmann-ruelle.jl`, `verify/lyap-eckmann-ruelle.jl`, `verify/lyap-eckmann-ruelle-oracle.py`
- Docs: `docs/src/api/timeseries.md`, `CHANGELOG.md`
- Configuration: `_config/decision-log.md` (D145, D163), `_config/catalogs/lyapunov.md`
- Stage outputs: `lyap-eckmann-ruelle-spec.md`, `lyap-eckmann-ruelle-test-plan.md`, `lyap-eckmann-ruelle-impl-notes.md`, `lyap-eckmann-ruelle-verification.md`, `lyap-eckmann-ruelle-lorenz.png`, `lyap-eckmann-ruelle-verify-log.txt`, this log

## Checks at this stage

Suites `lyap-eckmann-ruelle` (208), `embedding` (194), `lyap-wolf` (277), `lyap-rosenstein` (220) and `lyap-kantz` (324) pass with bounds checks; layering, documentation build, `icm_validate.py` and the script tests pass. The other suites, Aqua and JET ran at stage 03 and run again in CI.

## Open

- No test notices a plain sum in place of the compensated sum.
- Study p4 needs a rule for spurious exponents (L1) and a control series with the same correlations (L3, D163). At K = 10 no dimension gave a reliable exponent up to N = 3 x 10^4.
