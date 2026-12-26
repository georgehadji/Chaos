"""Per-slug pipeline status for the ICM workspaces (the `status` and `status <slug>` triggers).

Usage: python scripts/icm_status.py [slug] [--root DIR]
A stage is COMPLETE for a slug when an artifact named in its Outputs table exists for that slug, and DRAFT when a line
among the first ten of such a Markdown file starts with DRAFT (bold or not, capitals).
Amendment artifacts ([slug]-d<NNN>-*) are listed per slug with the stages they reached.
"""
import fnmatch
import re
import sys
from pathlib import Path

WORKSPACES = ["literature-review", "module-build", "study", "paper"]


def stage_patterns(context_text):
    """Output artifact patterns of a stage, e.g. '*-search-plan.md' or '*/' for a folder."""
    outs = re.search(r"^## Outputs\n(.*)", context_text, re.M | re.S)
    found = re.findall(r"`output/\[[a-z]+\]([^`]*)`", outs.group(1) if outs else "")
    return [p if p.endswith("/") else "*" + p for p in found]


def is_draft(path):
    """True for a Markdown file with a line among its first ten that starts with DRAFT."""
    if path.suffix != ".md":
        return False
    head = path.read_text(encoding="utf-8").splitlines()[:10]
    return any(re.match(r"\**DRAFT\b", line) for line in head)


def slugs_in(output_dir, patterns, drafts=False):
    """Set of slugs of the files and folders in output_dir matching a pattern; with drafts, of marked drafts only."""
    hits = set()
    if not output_dir.is_dir():
        return hits
    for entry in output_dir.iterdir():
        if drafts and not (entry.is_file() and is_draft(entry)):
            continue
        for pat in patterns:
            if pat == "/" and entry.is_dir():
                hits.add(entry.name)
            elif entry.is_file() and fnmatch.fnmatch(entry.name, pat):
                suffix = pat.lstrip("*")
                stem = re.escape(suffix).replace(r"\*", ".*")
                m = re.fullmatch(rf"(.+?){stem}", entry.name)
                if m:
                    hits.add(m.group(1))
    return hits


def stage_hits(root, ws, drafts=False):
    """Return (stage names, {name: set of stages with an artifact for that name})."""
    stages = sorted(d for d in (root / "workspaces" / ws / "stages").iterdir() if d.is_dir())
    table = {}
    for d in stages:
        pats = stage_patterns((d / "CONTEXT.md").read_text(encoding="utf-8"))
        for slug in slugs_in(d / "output", pats, drafts):
            table.setdefault(slug, set()).add(d.name)
    return [d.name for d in stages], table


def workspace_status(root, ws):
    """Return (stage names, {slug: set of complete stages})."""
    stages, table = stage_hits(root, ws)
    # A run starts in the first stage: a later-stage name without a first-stage artifact (a figure such as
    # lyap-benettin-convergence.png cut at its first hyphen, an amendment plan such as tangent-core-d44) is no slug.
    first = stages[0] if stages else None
    return stages, {s: done for s, done in table.items() if first in done}


def amendments(root, ws):
    """Return {slug: {tag: set of stages}} for amendment artifacts named [slug]-d<NNN>-*, e.g. experiments-d125."""
    stages, slugs = workspace_status(root, ws)
    out = {}
    for name, done in stage_hits(root, ws)[1].items():
        m = re.fullmatch(r"(.+)-(d\d+)", name)
        if m and m.group(1) in slugs:
            out.setdefault(m.group(1), {})[m.group(2)] = done
    return out


def latest(tags):
    """'; amendment d125 at 04-verify' for the highest-numbered amendment tag, or '' when there is none."""
    if not tags:
        return ""
    tag = max(tags, key=lambda k: int(k[1:]))
    return f"; amendment {tag} at {max(tags[tag])}"


def catalog_counts(root):
    counts = {}
    for p in sorted((root / "_config" / "catalogs").glob("*.md")):
        for status in re.findall(r"\| (planned|verified)(?: \([^|]*\))? \|$", p.read_text(encoding="utf-8"), re.M):
            counts[status] = counts.get(status, 0) + 1
    return counts


def render(stages, done, draft=frozenset()):
    return "  -->  ".join(f"[{s}] {'DRAFT' if s in draft else 'COMPLETE' if s in done else 'PENDING'}" for s in stages)


def main(argv):
    args = [a for a in argv[1:] if not a.startswith("--")]
    root = Path(argv[argv.index("--root") + 1]) if "--root" in argv else Path(".")
    if "--root" in argv:
        args.remove(argv[argv.index("--root") + 1])  # the raw value: Path() rewrites "./x" to "x"
    slug = args[0] if args else None
    for ws in WORKSPACES:
        stages, table = workspace_status(root, ws)
        amend = amendments(root, ws)
        drafts = stage_hits(root, ws, drafts=True)[1]
        if slug is None:
            print(f"{ws}: {len(table)} slug(s)")
            for s, done in sorted(table.items()):
                draft = drafts.get(s, set())
                note = f"; draft at {', '.join(sorted(draft))}" if draft else ""
                print(f"  {s}: {len(done - draft)}/{len(stages)} stages{note}{latest(amend.get(s, {}))}")
        elif slug in table:
            print(f"{ws} / {slug}\n  {render(stages, table[slug], drafts.get(slug, set()))}")
            for tag, done in sorted(amend.get(slug, {}).items(), key=lambda kv: int(kv[0][1:])):
                print(f"  amendment {tag}: {', '.join(sorted(done))}")
    if slug is None:
        print("catalogs: " + ", ".join(f"{k} {v}" for k, v in sorted(catalog_counts(root).items())))
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv))
