"""Study moon-obliquity, stage 04: tables and decisions of the frozen preregistration.

python verify/moon-obliquity-analysis.py <run directory> <output directory>

Reads <slug>-grid.tsv, -long.tsv, -future.tsv and -manifest.json; writes <slug>-tables.md and <slug>-zones.tsv.
"""
import csv
import hashlib
import json
import sys
from pathlib import Path

import numpy as np

SLUG = "moon-obliquity"
CASES = ("moon", "1.0", "1.22", "1.6")
RUNS = ("base", "half-step", "psi90", "psi180", "psi270", "thin")
THRESHOLD = 0.5


def read(path):
    with open(path) as f:
        rows = list(csv.DictReader(f, delimiter="\t"))
    return {k: np.array([r[k] if k in ("run", "case") else float(r[k]) for r in rows]) for k in rows[0]}


def take(table, **keys):
    m = np.all([table[k] == v for k, v in keys.items()], axis=0)
    return {k: v[m] for k, v in table.items()}


def chaotic(t):
    rough = np.zeros(len(t["p1"]))
    rough[1:-1] = np.abs(t["p1"][2:] - 2 * t["p1"][1:-1] + t["p1"][:-2])
    return (np.abs(t["p1"] - t["p2"]) > THRESHOLD) | (rough > THRESHOLD)


def zones(eps, flag):
    n = len(eps)
    inside = [flag[max(0, i - 5) : i + 6].mean() >= 0.5 for i in range(n)]
    runs, i = [], 0
    while i < n:
        j = i
        if inside[i]:
            while j + 1 < n and inside[j + 1]:
                j += 1
            if eps[j] - eps[i] > 0.5 - 1e-9:
                if runs and eps[i] - runs[-1][1] < 5 - 1e-9:
                    runs[-1][1] = eps[j]
                else:
                    runs.append([eps[i], eps[j]])
        i = j + 1
    return [tuple(float(x) for x in z) for z in runs]


def main_zone(z):
    return max(z, key=lambda x: x[1] - x[0]) if z else (np.nan, np.nan)


def table(head, rows):
    return "\n".join(["| " + " | ".join(head) + " |", "|" + "---|" * len(head)] + ["| " + " | ".join(map(str, r)) + " |" for r in rows]) + "\n"


def main(run_dir, out):
    run_dir, out = Path(run_dir), Path(out)
    out.mkdir(parents=True, exist_ok=True)
    manifest = json.loads((run_dir / f"{SLUG}-manifest.json").read_text(encoding="utf8"))
    for name, digest in manifest["files"].items():
        assert hashlib.sha256((run_dir / name).read_bytes().replace(b"\r\n", b"\n")).hexdigest() == digest, name  # git may write CRLF
    assert all(c["failed"] == 0 for c in manifest["chunks"])
    grid, long, future = (read(run_dir / f"{SLUG}-{k}.tsv") for k in ("grid", "long", "future"))
    d = {(r, c): take(grid, run=r, case=c) for r in RUNS for c in CASES}
    flag = {k: chaotic(t) for k, t in d.items()}
    z = {k: zones(t["eps0"], flag[k]) for k, t in d.items()}
    mz = {k: main_zone(v) for k, v in z.items()}
    base = {c: d["base", c] for c in CASES}
    at = lambda t, e: int(np.argmin(np.abs(t["eps0"] - e)))
    verdict = lambda ok: "PASS" if ok else "FAIL"
    within = lambda x, a, b: a <= x <= b

    h1 = lambda r: within(mz[r, "moon"][0], 55, 65) and within(mz[r, "moon"][1], 85, 95)
    h3 = lambda r: mz[r, "1.22"][0] <= 5 and within(mz[r, "1.22"][1], 75, 90)
    h4a = lambda r: within(mz[r, "1.6"][1], 80, 90)
    zone = lambda k: "none" if np.isnan(mz[k][0]) else f"{mz[k][0]:.1f} to {mz[k][1]:.1f}"
    m, i = base["moon"], at(base["moon"], 23.4)
    share50 = flag["base", "moon"][m["eps0"] <= 50].mean()
    s16 = base["1.6"]["max"] - base["1.6"]["min"]
    first30 = base["1.6"]["eps0"][np.argmax(s16 > 30)] if (s16 > 30).any() else np.nan
    s10, j = base["1.0"], at(base["1.0"], 23.4)
    lo, hi = future["obliquity"][1:].min(), future["obliquity"][1:].max()
    small = [take(grid, run=r, case="1.22") for r in ("base", "psi90", "psi180", "psi270")]
    t50 = np.concatenate([t["t50"][t["eps0"] <= 10] for t in small])
    over = {c: (take(long, case=c)["max"] > 85).mean() for c in CASES}
    decisions = [
        ("H1", f"main zone {zone(('base', 'moon'))} deg", verdict(h1("base"))),
        ("H2", f"chaotic share up to 50 deg {100 * share50:.1f} percent; obliquity {m['min'][i]:.2f} to {m['max'][i]:.2f} deg; f1 {m['f1'][i]:.4f}",
         verdict(share50 <= 0.01 and abs(m["min"][i] - 22.0) <= 0.2 and abs(m["max"][i] - 24.6) <= 0.2 and abs(m["f1"][i] - 50.4712) < 0.1)),
        ("H3", f"main zone {zone(('base', '1.22'))} deg; nearer printed value: {min((80, 85), key=lambda v: abs(v - mz['base', '1.22'][1])) if z['base', '1.22'] else 'none'}", verdict(h3("base"))),
        ("H4a", f"main zone {zone(('base', '1.6'))} deg", verdict(h4a("base"))),
        ("H4b", f"max - min at eps0 = 0: {s16[0]:.1f} deg", verdict(within(s16[0], 5, 15))),
        ("H4c", f"lowest eps0 with max - min above 30 deg: {first30:.1f} deg", verdict(within(first30, 2, 6))),
        ("H5", f"f1 {s10['f1'][j]:.2f}; future 1 Myr {lo:.2f} to {hi:.2f} deg",
         verdict(abs(s10["f1"][j] - 15.6) <= 0.3 and abs(lo - 15) <= 1 and abs(hi - 32) <= 1)),
        ("H6", f"starts above 50 deg within 5 Myr: {(t50 <= 5).sum()} of {len(t50)}; earliest {np.nanmin(t50) if np.isfinite(t50).any() else np.nan:.2f} Myr",
         verdict((t50 <= 5).any())),
        ("H7", f"share above 85 deg within 249.9 Myr: {100 * over['1.22']:.1f} percent (1.22), {100 * over['1.6']:.1f} percent (1.6)",
         verdict(over["1.22"] >= 0.01 and over["1.6"] >= 0.01)),
    ]
    text = [f"# Tables: {SLUG}\n", f"Generated by `verify/moon-obliquity-analysis.py` from the run of commit {manifest['git_sha']}. Angles in deg, rates in arcsec/yr.\n"]
    text += ["## T1 Decisions\n", table(("Hypothesis", "Result", "Verdict"), decisions)]
    text += ["Runs that give the verdict of `base` (of 6): " + ", ".join(f"{n} {sum(h(r) == h('base') for r in RUNS)}" for n, h in (("H1", h1), ("H3", h3), ("H4a", h4a))) + ".\n"]
    show = lambda zs: "; ".join(f"{a:.1f} to {b:.1f}" for a, b in zs) or "none"
    text += ["## T2 Zones\n", table(("Run", *CASES), [(r, *(show(z[r, c]) for c in CASES)) for r in RUNS])]
    e = m["eps0"]
    text += ["## T3 Share of chaotic starts, run base, percent\n",
             table(("eps0", *CASES), [(f"{a} to {a + 10}", *(f"{100 * flag['base', c][(e >= a) & (e < (a + 10 if a < 160 else 171))].mean():.0f}" for c in CASES)) for a in range(0, 170, 10)])]
    rows = []
    for r in ("half-step", "thin"):
        for c in CASES:
            q = ~flag["base", c]
            rows.append((r, c, zone(("base", c)), zone((r, c)), *(f"{np.quantile(np.abs(d[r, c][k] - base[c][k])[q], 0.99):.1e}" for k in ("mean", "f1"))))
    text += ["## T4 Numerical control\n", "Differences from `base` on the starts that are not chaotic in `base`, 99th percentile.\n",
             table(("Run", "Case", "Main zone, base", "Main zone, run", "mean", "f1"), rows)]
    rows = []
    for c in CASES:
        t = take(long, case=c)
        med = lambda x: f"{np.nanmedian(x):.1f}" if np.isfinite(x).any() else "-"
        rows.append((c, len(t["max"]), f"{t['max'].max():.1f}", int((t["max"] > 60).sum()), med(t["t60"]), int((t["max"] > 85).sum()), med(t["t85"])))
    text += ["## T5 Run long, 249.9 Myr, eps0 1 to 45 deg\n", table(("Case", "Starts", "Largest obliquity", "Above 60", "Median time, Myr", "Above 85", "Median time, Myr"), rows)]
    text += ["## T6 Start at eps0 = 23.4 deg, run base\n",
             table(("Case", "min", "mean", "max", "p1", "f1", "Diffusion"), [(c, *(f"{base[c][k][at(base[c], 23.4)]:.3f}" for k in ("min", "mean", "max", "p1", "f1")),
                   f"{abs(base[c]['p1'] - base[c]['p2'])[at(base[c], 23.4)]:.1e}") for c in CASES])]
    # exploratory, added after the run (not in the frozen plan)
    first = lambda t, m: f"{t['eps0'][np.argmax(m)]:.1f}" if m.any() else "none"
    rows = []
    for r in ("base", "psi90", "psi180", "psi270"):
        t = d[r, "1.6"]
        span, low = t["max"] - t["min"], t["eps0"] <= 25
        rows.append((r, f"{span[0]:.1f}", first(t, span > 25), first(t, span > 30), first(t, t["max"] > 30), f"{span[low].max():.1f}", f"{np.median(span[low & (t['eps0'] >= t['eps0'][np.argmax(span > 25)])]):.1f}"))
    text += ["## T7 Exploratory: case 1.6, first eps0 at which a quantity over 18 Myr passes a level\n",
             table(("Run", "max - min at eps0 = 0", "max - min > 25", "max - min > 30", "max > 30", "Largest max - min, eps0 up to 25", "Median max - min from the first value above 25 to eps0 = 25"), rows)]
    rows = []
    for c in ("1.0", "1.22", "1.6"):
        t = take(long, case=c)
        for a, b in ((1, 3), (4, 10), (11, 24), (25, 45)):
            q = t["max"][(t["eps0"] >= a) & (t["eps0"] <= b)]
            rows.append((c, f"{a} to {b}", len(q), *(int((q > v).sum()) for v in (30, 50, 60, 85)), f"{np.median(q):.1f}"))
    text += ["## T8 Exploratory: run long by initial obliquity, starts above a level in 249.9 Myr\n",
             table(("Case", "eps0", "Starts", "Above 30", "Above 50", "Above 60", "Above 85", "Median of the largest obliquity"), rows)]
    (out / f"{SLUG}-tables.md").write_text("\n".join(text), encoding="utf8", newline="\n")
    with open(out / f"{SLUG}-zones.tsv", "w", newline="\n") as f:
        f.write("run\tcase\tlower\tupper\n")
        f.writelines(f"{r}\t{c}\t{a:.1f}\t{b:.1f}\n" for (r, c), zs in z.items() for a, b in zs)
    print("\n".join(text))


if __name__ == "__main__":
    # self-check of the zone rule: two blocks with a gap of 3 deg merge, a block 0.3 deg wide is dropped
    x = np.arange(0, 1001) / 10
    y = ((x >= 20) & (x <= 30)) | ((x >= 33) & (x <= 40)) | ((x >= 60) & (x <= 60.2))
    assert len(zones(x, y)) == 1 and abs(zones(x, y)[0][0] - 20) < 0.11 and abs(zones(x, y)[0][1] - 40) < 0.11
    main(*sys.argv[1:])
