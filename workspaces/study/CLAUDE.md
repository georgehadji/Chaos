# Study

Run one preregistered numerical study per run. Each run is named by a slug, [study], which prefixes every output file.

## Folder Map

```
study/
├── CLAUDE.md          (you are here)
├── CONTEXT.md         (start here for task routing)
└── stages/
    ├── 01-design/       (Preregister)
    ├── 02-panel/        (Build the orbit panel)
    ├── 03-run/          (Run)
    ├── 04-analyze/      (Analyze)
    └── 05-report/       (Report results)
```

Shared references live in `/_config/`; onboarding is the repo-level `/setup/`.

## Triggers

| Keyword | Action |
|---------|--------|
| `setup` | Run `/setup/questionnaire.md` (repo level) |
| `status`, `status <slug>` | `python scripts/icm_status.py [slug]` (repo level): a stage is COMPLETE for a slug when an artifact of its Outputs table exists, and DRAFT while that file is marked as a draft |

## Routing

The task table is `CONTEXT.md`, section "Task Routing" (one home).

## What to Load

For each task, load the stage's `stages/NN-*/CONTEXT.md` (stage per task: `CONTEXT.md`, "Task Routing") and only its Inputs rows.
Do NOT load, for any task: `workspaces/module-build/` outputs (Pattern 14: the library is used as a package, never via build notes). One exception (D162): stage 01 reads the sections that its Inputs table names, for the known limits of the methods in scope.

## Stage Handoffs

Each stage writes to its own `output/`, file names prefixed by the slug. The next stage reads from there. Edit an output and the next stage picks up the edit.
