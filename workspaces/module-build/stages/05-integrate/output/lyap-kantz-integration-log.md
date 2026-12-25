# Integration log: lyap-kantz

Milestone M6. Work on `main`, no pull request. Stage 05 of `workspaces/module-build`.

## Catalog

Row L18 flipped from `planned` to `verified (not checked against Kantz1994)`; HeggerKantzSchreiber1999 added as its source (K1).

Evidence: `../../04-verify/output/lyap-kantz-verification.md`, accepted 2026-12-25 (owner: "Εγκρίνω, στάδιο 05"). Criteria 1 to 12 pass, criterion 13 was dropped by the owner as the spec allows (K8), criterion 14 is a report; no review finding is open.

## Commits

- `b9232e1` stage 01: spec
- `2f04f3f` stages 02 and 03: tests and code
- `50c479f` stage 04: verification and amendment D144
- the commit that adds this log: stage 05

## Files

- Code: `src/TimeSeries/` (`TimeSeries.jl`, `kantz.jl`, `CONTEXT.md`)
- Tests, bench and verification: `test/lyap-kantz/runtests.jl`, `bench/lyap-kantz.jl`, `verify/lyap-kantz.jl`, `verify/lyap-kantz-oracle.py`
- Docs: `docs/src/api/timeseries.md`, `CHANGELOG.md`
- Configuration: `_config/decision-log.md` (D144), `_config/catalogs/lyapunov.md`, `_config/bibliography/references.bib`, `_config/bibliography/lyapunov.md`
- Stage outputs: `lyap-kantz-spec.md`, `lyap-kantz-test-plan.md`, `lyap-kantz-impl-notes.md`, `lyap-kantz-verification.md`, `lyap-kantz-finite-n.png`, `lyap-kantz-verify-log.txt`, this log

## Open

- Kantz1994 has not been read. If it is supplied, the spec is compared with it and amended (K1).
- Study p4 needs a control series with the same correlations, besides the samples in random order (D144), a rule for the range of steps, and one for the ball size with its counts (L4).
- At K = 10 no exponent can be read up to N = 10^5, so p4 may report "no linear region".
- The spec of `lyap-rosenstein` does not mention correlated noise; the point of D144 holds there too.
