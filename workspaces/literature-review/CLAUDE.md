# Literature Review

Find, verify and promote references for one topic per run. Each run is named by a slug, [topic], which prefixes every output file.

## Folder Map

```
literature-review/
├── CLAUDE.md          (you are here)
├── CONTEXT.md         (start here for task routing)
└── stages/
    ├── 01-scope/        (Plan a search)
    ├── 02-search/       (Run and screen the search)
    ├── 03-verify/       (Verify candidates)
    ├── 04-synthesize/   (Annotate papers (optional))
    └── 05-promote/      (Merge into the bibliography)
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
Do NOT load, for any task: other workspaces; `_config/catalogs/` except rows named in the plan.

## Stage Handoffs

Each stage writes to its own `output/`, file names prefixed by the slug. The next stage reads from there. Edit an output and the next stage picks up the edit.
