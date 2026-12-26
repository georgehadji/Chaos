"""Study obliquity-indicators, stage 04: tables and decisions of the frozen preregistration.

python verify/obliquity-indicators-analysis.py <run directory> <output directory>
python verify/obliquity-indicators-analysis.py <calibration table> <output directory>    (stage 01: the same tables on the open interval)

Reads <slug>-<run>.tsv and <slug>-manifest.json; writes <slug>-tables.md.
"""
import csv
import hashlib
import json
import sys
from pathlib import Path

import numpy as np

SLUG = "obliquity-indicators"
CASES = ("moon", "1.0", "1.22", "1.6")
TIMES = ("2.25", "4.5", "9.0", "18.0", "36.0")
END, LONG = "36.0", "180.0"
LIMIT = {"fli": dict(zip((*TIMES, LONG), (6.5, 7.3, 8.0, 9.0, 12.0, 40.0))),
         "meg": dict(zip(TIMES, (2.1, 2.2, 2.3, 2.7, 3.2))),
         "q": dict(zip((*TIMES, LONG), (0.06, 0.035, 0.05, 0.10, 0.20, 0.5)))}
WIDENING = 0.8                 # deg
ORBIT_LINES = (17.758, 18.845)  # arcsec/yr, the two largest lines of the orbit plane near the precession rate (Laskar2004a, Table 5)
GOAL = 0.90                    # balanced accuracy


def read(path):
    with open(path) as f:
        rows = list(csv.DictReader(f, delimiter="\t"))
    data = {k: np.array([r[k] if k == "case" else float(r[k]) for r in rows]) for k in rows[0]}
    return {c: {k: v[data["case"] == c] for k, v in data.items()} for c in CASES}


def diffusion(t, time):
    p, p2 = t["p1_" + time], t["p2_" + time]
    rough = np.zeros(len(p))
    rough[1:-1] = np.abs(p[2:] - 2 * p[1:-1] + p[:-2])
    return np.maximum(np.abs(p - p2), rough)


def value(t, name, time):
    return diffusion(t, time) if name == "q" else t[f"{name}_{time}"]


def label(t, name, time):
    return value(t, name, time) > LIMIT[name][time]


def zones(eps, flag):
    """Zone rule of study moon-obliquity."""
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


def cover(eps, zs):
    return np.any([(eps >= a - 1e-9) & (eps <= b + 1e-9) for a, b in zs], axis=0) if zs else np.zeros(len(eps), bool)


def balanced(flag, truth):
    return (flag[truth].mean() + (~flag[~truth]).mean()) / 2


def auc(x, truth):
    order = np.argsort(np.argsort(x, kind="stable"), kind="stable")
    n = truth.sum()
    return (order[truth].sum() - n * (n - 1) / 2) / (n * (len(truth) - n))


def reference(t):
    a, b = label(t, "fli", LONG), label(t, "q", LONG)
    return a, a == b


def first_time(t, name):
    truth, known = reference(t)
    ok = [T for T in TIMES if balanced(label(t, name, T)[known], truth[known]) >= GOAL]
    return float(ok[0]) if ok else np.inf


def votes(t):
    """Long-run votes for "chaotic": FLI, diffusion, widening of the obliquity range."""
    wide = (t["max"] - t["min"]) - (t["max36"] - t["min36"]) > WIDENING
    return label(t, "fli", LONG).astype(int) + label(t, "q", LONG) + wide, wide


def split(t):
    a, b = label(t, "fli", END), label(t, "q", END)
    total, wide = votes(t)
    return a, b, total >= 2, wide


def false_alarms(t):
    a, b, _, _ = split(t)
    pick = b & ~a & (t["eps0"] <= 30)
    line = np.any([np.abs(t[k] - v) < 0.25 for k in ("p1_36.0", "p2_36.0") for v in ORBIT_LINES], axis=0)
    return pick.sum(), (pick & line & ~label(t, "fli", LONG)).sum()


def table(head, rows):
    return "\n".join(["| " + " | ".join(head) + " |", "|" + "---|" * len(head)] + ["| " + " | ".join(map(str, r)) + " |" for r in rows]) + "\n"


def h1(run):
    share = {}
    for c in CASES:
        e = run[c]["eps0"]
        share[c] = float((cover(e, zones(e, label(run[c], "fli", END))) == cover(e, zones(e, label(run[c], "q", END)))).mean())
    return share, all(v >= 0.95 for v in share.values())


def h2(run):
    """(a) tangent-only and (b) frequency-only starts: majority of the long run says chaotic; (c) frequency-only: FLI stays below its limit. Counts and verdicts."""
    x = {c: split(run[c]) for c in CASES}
    tangent = np.concatenate([a & ~b for a, b, _, _ in x.values()])
    frequency = np.concatenate([~a & b for a, b, _, _ in x.values()])
    truth = np.concatenate([v[2] for v in x.values()])
    calm = np.concatenate([~label(run[c], "fli", LONG) for c in CASES])
    counts = [(int(truth[m].sum()), int(m.sum())) for m in (tangent, frequency)] + [(int(calm[frequency].sum()), int(frequency.sum()))]
    return counts, [None if n == 0 else k / n > g if g == 0.5 else k / n >= g for (k, n), g in zip(counts, (0.5, 0.5, 0.75))]


def frequency_only(run):
    return {c: int((label(run[c], "q", END) & ~label(run[c], "fli", END)).sum()) for c in CASES}


def h5(run, series):
    a, b = frequency_only(run), frequency_only(series)
    return a, b, all(b[c] <= a[c] / 2 for c in ("moon", "1.0"))


def h3(run):
    tan = {c: min(first_time(run[c], "fli"), first_time(run[c], "meg")) for c in CASES}
    frq = {c: first_time(run[c], "q") for c in CASES}
    return tan, frq, sum(np.isfinite(frq[c]) and frq[c] <= tan[c] / 2 for c in CASES) >= 3


def h4(runs):
    x = [false_alarms(r["1.0"]) for r in runs]
    n, k = sum(int(v[0]) for v in x), sum(int(v[1]) for v in x)
    return k, n, ("PASS" if k / n >= 0.8 else "FAIL") if n >= 20 else "UNDECIDED"


def load(source):
    source = Path(source)
    if source.is_file():
        return {"calibration": read(source), "series": read(source.with_name(source.stem + "-series.tsv"))}, "the calibration tables (36 Myr before present and earlier)"
    manifest = json.loads((source / f"{SLUG}-manifest.json").read_text(encoding="utf8"))
    for name, digest in manifest["files"].items():
        assert hashlib.sha256((source / name).read_bytes().replace(b"\r\n", b"\n")).hexdigest() == digest, name  # git may write CRLF
    assert all(c["failed"] == 0 for c in manifest["chunks"])
    names = list(dict.fromkeys(c["run"] for c in manifest["chunks"]))
    return {n: read(source / f"{SLUG}-{n}.tsv") for n in names}, f"the run of commit {manifest['git_sha']}"


def main(source, out):
    out = Path(out)
    out.mkdir(parents=True, exist_ok=True)
    runs, origin = load(source)
    first = next(iter(runs))
    base, long = runs[first], [n for n, r in runs.items() if "fli_" + LONG in r["moon"]]
    say = lambda ok: "UNDECIDED" if ok is None else "PASS" if ok else "FAIL"
    show = lambda zs: "; ".join(f"{a:.1f} to {b:.1f}" for a, b in zs) or "none"
    myr = lambda x: f"{x:g}" if np.isfinite(x) else "above 36"
    s, ok1 = h1(base)
    count2, ok2 = h2(base)
    tan, frq, ok3 = h3(base)
    if series := runs.get("series"):
        x5, y5, ok5 = h5(base, series)
    k4, n4, v4 = h4([runs[n] for n in long])
    text = [f"# Tables: {SLUG}\n", f"Generated by `verify/{SLUG}-analysis.py` from {origin}. Run `{first}` unless a table says otherwise. Angles in deg, times in Myr, rates in arcsec/yr.\n", "## T1 Decisions\n",
            table(("Hypothesis", "Result", "Verdict"),
                  [("H1", "grid in the same zone class: " + ", ".join(f"{100 * s[c]:.1f} percent ({c})" for c in CASES), say(ok1)),
                   *((f"H2{x}", f"{m}: {k} of {n} ({100 * k / max(n, 1):.0f} percent)", say(v)) for x, m, (k, n), v in
                     zip("abc", ("tangent-only starts, majority of the long run says chaotic", "frequency-only starts, majority says chaotic", "frequency-only starts, FLI at 180 Myr below its limit"), count2, ok2)),
                   ("H3", "first time with balanced accuracy 0.90, tangent / frequency: " + ", ".join(f"{myr(tan[c])} / {myr(frq[c])} ({c})" for c in CASES), say(ok3)),
                   ("H4", f"{k4} of {n4} frequency-only starts up to 30 deg at 1.0, runs {', '.join(long)}", v4),
                   *([("H5", "frequency-only starts, base / series: " + ", ".join(f"{x5[c]} / {y5[c]} ({c})" for c in CASES), say(ok5))] if series else [])]),
            "## T2 Zones at 36 Myr\n",
            table(("Run", "Method", *CASES), [(n, m, *(show(zones(r[c]["eps0"], label(r[c], k, END))) for c in CASES)) for n, r in runs.items() for m, k in (("tangent", "fli"), ("frequency", "q"))]),
            "## T3 Labels at 36 Myr and the votes of the long run\n",
            "Votes for chaotic among the starts where the methods disagree: FLI at 180 Myr, diffusion at 180 Myr, widening of the obliquity range.\n"]
    rows = []
    for c in CASES:
        a, b, truth, wide = split(base[c])
        for name, m in (("both chaotic", a & b), ("both regular", ~a & ~b), ("tangent only", a & ~b), ("frequency only", ~a & b)):
            rows.append((c, name, m.sum(), *(int(x[m].sum()) for x in (label(base[c], "fli", LONG), label(base[c], "q", LONG), wide, truth, label(base[c], "fli", LONG) & label(base[c], "q", LONG)))))
    text += [table(("Case", "Labels at 36 Myr", "Starts", "FLI", "Diffusion", "Widening", "Majority", "FLI and diffusion"), rows), "## T4 Balanced accuracy and AUC against the reference\n"]
    rows = []
    for c in CASES:
        truth, known = reference(base[c])
        for m, k in (("FLI", "fli"), ("MEGNO", "meg"), ("diffusion", "q")):
            rows.append((c, m, f"{(truth & known).sum()} / {(~truth & known).sum()}", *(f"{balanced(label(base[c], k, T)[known], truth[known]):.3f} ({auc(value(base[c], k, T)[known], truth[known]):.3f})" for T in TIMES)))
    text += [table(("Case", "Statistic", "Chaotic / regular", *(f"{T} Myr" for T in TIMES)), rows), "## T5 Robustness: the decisions on every run\n"]
    rows, verdicts = [], []
    for n, r in runs.items():
        share, a = h1(r)
        verdicts.append([a])
        row = [n, f"{say(a)} (lowest {100 * min(share.values()):.1f})"]
        if n in long:
            k, b = h2(r)
            x, y, d = h3(r)
            verdicts[-1] += [*b, d]
            row += [", ".join(f"{say(v)} ({i} of {j})" for v, (i, j) in zip(b, k)), f"{say(d)} ({', '.join(myr(x[c]) + ' / ' + myr(y[c]) for c in CASES)})", "%d of %d" % false_alarms(r["1.0"])[::-1]]
        else:
            row += ["-"] * 3
        rows.append(row)
    text += [table(("Run", "H1", "H2a, b, c", "H3", "H4 count"), rows),
             "Runs with the verdict of `" + first + "`: " + ", ".join(f"{h} {sum(v[i] == verdicts[0][i] for v in verdicts if len(v) > i)} of {sum(len(v) > i for v in verdicts)}" for i, h in enumerate(("H1", "H2a", "H2b", "H2c", "H3"))) + ".\n",
             "## T6 Sensitivity: one limit changed, run " + first + "\n"]
    rows, keep = [], {k: dict(v) for k, v in LIMIT.items()}
    for name, change in (("FLI limit at 180 Myr 25", ("fli", LONG, 25.0)), ("FLI limit at 180 Myr 60", ("fli", LONG, 60.0)), ("diffusion limit at 180 Myr 1.0", ("q", LONG, 1.0)), ("diffusion limit at 180 Myr 0.3", ("q", LONG, 0.3)),
                         ("diffusion limit at 36 Myr 0.5", ("q", END, 0.5)), ("FLI limit at 36 Myr 10", ("fli", END, 10.0)), ("FLI limit at 36 Myr 16", ("fli", END, 16.0))):
        LIMIT[change[0]][change[1]] = change[2]
        k, b = h2(base)
        share, a = h1(base)
        x, y, d = h3(base)
        rows.append((name, f"{say(a)} (lowest {100 * min(share.values()):.1f})", ", ".join(f"{say(v)} ({i} of {j})" for v, (i, j) in zip(b, k)), f"{say(d)} ({', '.join(myr(x[c]) + ' / ' + myr(y[c]) for c in CASES)})"))
        LIMIT[change[0]][change[1]] = keep[change[0]][change[1]]
    text += [table(("Change", "H1", "H2a, b, c", "H3"), rows), "## T7 Growth rate\n",
             "ln of the growth at 180 Myr divided by the time, per Myr, on the starts of the reference.\n"]
    rows = []
    for c in CASES:
        truth, known = reference(base[c])
        lam = base[c]["fli_" + LONG] / float(LONG)
        rows.append((c, *(f"{v:.2f}" for m in (truth & known, ~truth & known) for v in np.percentile(lam[m], [10, 50, 90])), f"{1 / np.median(lam[truth & known]):.2f}"))
    text += [table(("Case", "chaotic 10", "50", "90 percent", "regular 10", "50", "90 percent", "Lyapunov time, median, Myr"), rows)]
    (out / f"{SLUG}-tables.md").write_text("\n".join(text), encoding="utf8", newline="\n")
    print("\n".join(text))


if __name__ == "__main__":
    # self-check of the zone rule and of the scores
    x = np.arange(0, 1001) / 10
    y = ((x >= 20) & (x <= 30)) | ((x >= 33) & (x <= 40)) | ((x >= 60) & (x <= 60.2))
    assert len(zones(x, y)) == 1 and abs(zones(x, y)[0][0] - 20) < 0.11 and abs(zones(x, y)[0][1] - 40) < 0.11
    assert auc(x, x > 50) == 1 and balanced(x > 50, x > 50) == 1 and abs(balanced(x > -1, x > 50) - 0.5) < 1e-12
    main(*sys.argv[1:])
