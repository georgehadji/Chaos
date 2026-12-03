# Chaos

Research on Lyapunov exponents, chaos indicators and symplectic integration, built with ICM (Interpretable Context Methodology). Library: Julia package `Chaoslab`. License: GPL-3.0-or-later.

## Folder Map

```
Chaos/
├── CLAUDE.md, CONTEXT.md   (Layer 0, Layer 1: you are here)
├── _core/                  (ICM conventions and templates, MIT)
├── _config/                (Layer 3: shared references, canonical facts)
├── setup/                  (onboarding questionnaire)
├── workspaces/
│   ├── workspace-builder/  (ICM builder; produced this structure)
│   ├── literature-review/  (one run per topic)
│   ├── module-build/       (one run per library module)
│   ├── study/              (one run per study)
│   └── paper/              (one run per paper, optional)
├── schema/                 (HDF5 run-store contract, Julia and Python)
├── src/ test/ bench/       (Julia package, built from milestone M0; module contracts in src/*/CONTEXT.md)
├── bin/                    (command-line entry chaoslab.jl: panel, run, pilot)
├── ext/                    (CUDA package extension, D29)
├── docs/                   (Documenter.jl site, own environment)
├── .github/                (CI workflow)
├── verify/                 (stage-04 oracle and GPU scripts, own environment, D27)
├── scripts/                (ICM mechanics, Python stdlib)
├── python/nbody/           (REBOUND adapters, P6 only)
└── data/                   (run outputs and full texts, git-ignored)
```

## Rules

- Subagents run on Sonnet 5.5; the easiest mechanical subagent tasks (listing, formatting, status) on Haiku 5.5. Never Opus for subagents.
- Never cite from memory. Only keys in `_config/bibliography/references.bib`; never anything in `unverified.md`.
- Commits are fine at the stage that says so; push whenever needed, never force-push (D45); every PR or submission needs explicit human approval.
- No em dashes. Names in `workspaces/`, `_config/`, `setup/`, `schema/` are lowercase-with-hyphens; code and tooling files follow their ecosystem (`Project.toml`, `src/Chaoslab.jl`, `scripts/icm_validate.py`).
- Each fact has one home (see `_config/CONTEXT.md`). Point to it; do not copy it.
- Structural decisions go into `_config/decision-log.md`; review `_config/risks.md` at every milestone exit.
- When the documentation and existing code conflict, follow the code's conventions, and in your final reply, list all the inconsistencies you found.

## Triggers

| Keyword | Action |
|---------|--------|
| `setup` | Run `setup/questionnaire.md` |
| `status` | `python scripts/icm_status.py`: per workspace, one line per slug (stages complete, latest amendment) plus catalog `Status` counts |
| `status <slug>` | `python scripts/icm_status.py <slug>`: pipeline diagram for one topic, module, study or paper, with its amendments |

## Routing

The task table and the shared resources are `CONTEXT.md` (one home). Shared facts: `_config/CONTEXT.md`.
