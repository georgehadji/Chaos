# Experiments Amendment D138: implementation notes (2026-12-23)

Spec: `../../01-spec/output/experiments-spec.md`, "Amendment D138". Tests: `test/experiments/ex_d138.jl`.

## Changes

| File | Change |
|------|--------|
| `src/Experiments/run_systems_estimators.jl` | R of a `clv` item is the size of its result arrays (item 1) |
| `src/Experiments/run_groups.jl` | second method of `tasks_for`: the old count, bounded by `f * free_bytes / b`, at least 1 (item 2); used by the group (warm-up and measured run) and by the rerun; `run_item` is enclosed by the hook `item` |
| `src/Experiments/run_pilot.jl` | the same bound for a pilot group; keyword `free_bytes` |
| `src/Experiments/run_campaign.jl` | field `item` of `RunHooks` |
| `src/Experiments/runner-notes.md` | one sentence on the bound |

Item 3 needed no code: the cost rows already use the task count of the group.

## Points the spec does not state

- `RunHooks(item = f)` and `run_pilot(...; free_bytes)`: approved with the tests (owner: "Εγκρίνω, στάδιο 03").
- The bound uses `s.f`, the value the manifest records (0.5), with exact arithmetic as in `group_capacity`.
- The bound also holds for a group planned for the device, so it covers a fallback to the CPU.

## Limits

- The pilot counts a `clv` item at the study window, not at `pilot.clv_window`. With a pilot window below the study window, as in `p3-higher-dimensions-2` (1000 and 100000), the pilot runs fewer tasks than would fit. With a larger pilot window the bound would be too weak.
- The field `capacity` of a pilot cost row still reads the free memory when the report is written, not `free_bytes`.
- The free memory is read once, at the session start. Another program that takes memory later is not seen; f = 0.5 is the only margin.
- The item hash holds the code version, so chunks computed before D138 are stale for the new code.

## Test results (2026-12-23)

- `ex_d138.jl`: 29 of 29. Tests unchanged since stage 02.
- Experiments suite in five parts that together run all 59 files: 4861 + 4427 + 2289 + 1384 + 29 = 12990 pass, 0 fail, 0 error. The golden records and plan hashes (D138d) are among them.
- Quality (Aqua, JET) 12 of 12, layering 2 of 2.
- Analysis suite (it reads stores of the runner), in three parts: 1287 + 1476 + 749 = 3512 pass, 0 fail, 0 error.
- Not run here: coverage, the `bench/` budget (no numerical kernel changed), the other modules (no file of theirs changed; CI runs the full suite), D138e (stage 04).
