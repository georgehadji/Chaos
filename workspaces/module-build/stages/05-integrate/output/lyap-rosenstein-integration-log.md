# Integration log: lyap-rosenstein

Milestone M6. Work on `main`, no pull request. Stage 05 of `workspaces/module-build`.

## Catalog

Row L17 flipped from `planned` to `verified`.

Evidence: `../../04-verify/output/lyap-rosenstein-verification.md`, accepted 2026-12-25 (owner: "Εγκρίνω, στάδιο 05"). Criteria 1 to 12, D143a and D143b pass, criterion 13 was dropped by the owner as the spec allows (R7), criterion 14 is a report; no review finding is open.

## Commits

- `497e555` stage 01: spec
- `3ae7f2d` stages 02 and 03: tests and code
- `d68a928` stage 04: verification and amendment D143
- the commit that adds this log: stage 05

## Files

- Code: `src/TimeSeries/` (`TimeSeries.jl`, `rosenstein.jl`, `CONTEXT.md`)
- Tests, bench and verification: `test/lyap-rosenstein/runtests.jl`, `bench/lyap-rosenstein.jl`, `verify/lyap-rosenstein.jl`, `verify/lyap-rosenstein-oracle.py`, `verify/lyap-wolf.jl` (runs its main part only when called directly)
- Docs: `docs/src/api/timeseries.md`, `CHANGELOG.md`
- Configuration: `_config/decision-log.md` (D143), `_config/catalogs/lyapunov.md`
- Stage outputs: `lyap-rosenstein-spec.md`, `lyap-rosenstein-test-plan.md`, `lyap-rosenstein-impl-notes.md`, `lyap-rosenstein-verification.md`, `lyap-rosenstein-finite-n.png`, `lyap-rosenstein-verify-log.txt`, this log

## Open

- The exponent depends on the range of steps, and the module does not choose it. Study p4 must preregister a rule and compare with the same samples in random order (criterion 14b).
- At K = 10 no exponent can be read up to N = 10^5, so p4 may report "no linear region" (R6).
- Commit `3ae7f2d` holds the error that D143 fixes; use `d68a928` or later.
- The fix of D143 had no second review.
