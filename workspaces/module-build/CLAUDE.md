# Module Build

Build one verified Julia library module per run, test first. Each run is named by a slug, [module], which prefixes every output file.

## Folder Map

```
module-build/
├── CLAUDE.md          (you are here)
├── CONTEXT.md         (start here for task routing)
└── stages/
    ├── 01-spec/         (Write the math spec)
    ├── 02-tests/        (Write failing tests)
    ├── 03-implement/    (Write the code)
    ├── 04-verify/       (Verify against oracles)
    └── 05-integrate/    (Flip status and commit)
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
Do NOT load, for any task: study, paper and literature-review outputs; catalog rows of other modules.

## Stage Handoffs

Each stage writes to its own `output/`, file names prefixed by the slug. The next stage reads from there. Edit an output and the next stage picks up the edit.
