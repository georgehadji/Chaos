"""Study moonless-obliquity-gyr, stage 04: tables and decisions of the frozen preregistration.

python verify/moonless-obliquity-gyr-analysis.py <data directory> <manifest directory> <output directory>
python verify/moonless-obliquity-gyr-analysis.py self-check [<directory for the tables of the artificial files>]

Reads the run tables; writes <slug>-tables.md, and for the figures <slug>-curves.tsv (S60 and S85 every 50 Myr) and <slug>-solutions.tsv (S85 per solution).
"""
import hashlib
import importlib.util
import json
import sys
import tempfile
from pathlib import Path

import numpy as np

SLUG = "moonless-obliquity-gyr"
_spec = importlib.util.spec_from_file_location("parent", Path(__file__).with_name("moon-obliquity-analysis.py"))
parent = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(parent)
table = parent.table
PANEL = [-1150, -1115, -915, -850, -785, -715, -615, -585, -515, -450, -385, -285, -215, -25, -15, 15,
         115, 250, 285, 315, 350, 415, 485, 585, 675, 685, 850, 985, 1015, 1075, 1085, 1150]
NAMES = [("m" if i < 0 else "p") + str(abs(i)) for i in PANEL]
SETS = {"base": NAMES, "half-step": [NAMES[0], NAMES[16]], **{f"epoch-{e}": NAMES[::4] for e in (5, 10, 15)}}
SPINS = (1.0, 1.22, 1.4, 1.6, 1.8, 2.0, 2.2, 2.4)
LEVELS = (60, 65, 70, 80, 84, 85)
MARKS = (250.0, 1000.0, 2000.0, 4000.0, 4500.0)  # Myr
NBOOT = 10_000
WIDE = 0.65 * 85
SLOW = 1 - 2 ** (-4500 / 6000)                    # share that passes within 4.5 Gyr at a constant rate with a median of 6 Gyr
verdict = lambda ok: "PASS" if ok else "FAIL"


def load(data, run, names):
    """Arrays by solution, spin and start: t[level] in Myr (inf if not reached), lo and hi at the marks; and the time seen per solution."""
    raw, seen = [], []
    for name in names:
        with open(Path(data) / f"{SLUG}-{run}-{name}.tsv", encoding="utf8") as f:
            meta = json.loads(f.readline()[2:])
            f.readline()
            x = np.array([line.split("\t")[1:] for line in f], float)
        assert (meta["run"], meta["solution"], meta["failed"]) == (run, name, 0), (run, name)
        assert x.shape == (len(SPINS) * 180, 19) and (x[:, 0] == np.repeat(SPINS, 180)).all()
        raw.append(x.reshape(len(SPINS), 180, 19))
        seen.append(meta["seen_myr"])
    x, seen = np.array(raw), np.array(seen)
    t = np.where(np.isnan(x[..., 3:9]), np.inf, x[..., 3:9])
    d = dict(t={v: t[..., i] for i, v in enumerate(LEVELS)}, lo=x[..., 9:14], hi=x[..., 14:19], seen=seen, eps0=x[0, 0, :, 1], psi0=x[0, 0, :, 2])
    for j, m in enumerate(MARKS):                                    # every mark inside the time seen has a finite range, no mark beyond it has one
        assert (np.isfinite(d["hi"][..., j]) == (seen >= m)[:, None, None]).all(), (run, m)
    assert (t <= seen[:, None, None, None])[np.isfinite(t)].all()
    return d


def boot(n, seed=174):
    """Bootstrap weights: how often each of the n solutions is drawn."""
    draws = np.random.default_rng(seed).integers(0, n, (NBOOT, n))
    return np.array([np.bincount(r, minlength=n) for r in draws])


def interval(v):
    return np.percentile(v, (2.5, 97.5))


def share(d, level, T):
    """S(level, T) per solution and spin. A start of a cut solution that did not pass the level before the cut counts as not passed."""
    return (d["t"][level] <= T).mean(2)


def km(t, seen, w=None, q=0.5):
    """Kaplan-Meier quantile of the first passage; t by solution and start, w the weight of each solution. inf if the curve stays above 1 - q. With q = None the share that passed at the end."""
    w = np.ones((1, len(t)), int) if w is None else w
    end = np.minimum(t, seen[:, None])
    order = np.lexsort((np.isinf(t).ravel(), end.ravel()))          # at equal times passages come before censorings
    sol = np.repeat(np.arange(len(t)), t.shape[1])[order]
    time, event = end.ravel()[order], np.isfinite(t).ravel()[order]
    out = []
    for row in w:
        ww = row[sol]
        risk = ww.sum() - np.cumsum(ww) + ww
        s = np.cumprod(np.where(event & (risk > 0), 1 - ww / np.maximum(risk, 1), 1.0))
        out.append(1 - s[-1] if q is None else time[np.argmax(s <= 1 - q + 1e-12)] if s[-1] <= 1 - q + 1e-12 else np.inf)
    return np.array(out)


def icc(p, w=None, k=180):
    """Intraclass correlation of a yes-no indicator, one-way analysis of variance; p the share of yes per solution, k starts each. nan if all are equal."""
    w = np.ones((1, len(p))) if w is None else w
    n = w.sum(1)
    mean = w @ p / n
    between = k * (w * (p - mean[:, None]) ** 2).sum(1) / (n - 1)
    within = k * (w @ (p * (1 - p))) / (n * (k - 1))
    with np.errstate(invalid="ignore"):
        return (between - within) / (between + (k - 1) * within)


def decide(d):
    """Decisions Q1 to Q4 on the solutions of `d`: rows for table T1 and the numbers behind them."""
    w = boot(len(d["seen"]))
    lower = lambda level: np.array([interval(w @ share(d, level, 4500.0)[:, j] / w.shape[1])[0] for j in range(8)])
    q1 = lambda level=85, limit=0.01: int((lower(level) > limit).sum())
    rows = [("Q1", f"lower bound of S85(4.5 Gyr) above 0.01 at {q1()} of 8 spin rates, needed 4", verdict(q1() >= 4))]

    def q2(level=65):
        t = d["t"][level][:, 1]
        med, (lo, hi) = km(t, d["seen"])[0], interval_inf(km(t, d["seen"], w))
        crossed, top = km(t, d["seen"], q=None)[0], interval(km(t, d["seen"], w, q=None))[1]
        out = verdict(700 <= med <= 6000) if np.isfinite(med) else "FAIL" if top < SLOW and (d["seen"] >= 4500).any() else "UNDECIDED"
        return f"median of the first time above {level} deg at spin 1.22: {gyr(med)} ({gyr(lo)} to {gyr(hi)}); {crossed:.3f} of the starts pass it within 4.5 Gyr, upper bound {top:.3f}, too slow below {SLOW:.3f}", out
    rows.append(("Q2", *q2()))
    width = (d["hi"] - d["lo"])[:, 0]
    narrow = lambda k: float((width[d["seen"] >= MARKS[k], :, k] <= WIDE).mean())      # a solution cut before the mark is left out
    n3 = int((d["seen"] >= 4000).sum())
    s3 = narrow(3) if n3 else np.nan
    rows.append(("Q3", f"{s3:.4f} of the starts at spin 1.0 cover at most {WIDE:.2f} deg in 4 Gyr, needed 0.99; {n3} solutions; after 1 Gyr {narrow(1):.4f}, after 2 Gyr {narrow(2):.4f}",
                 verdict(s3 >= 0.99) if n3 else "UNDECIDED"))
    s60 = share(d, 60, 1000.0)[d["seen"] >= 1000]                    # a solution cut before 1 Gyr would add variance of its own
    j = int(np.argmin(abs(s60.mean(0) - 0.5)))
    b = icc(s60[:, j], boot(len(s60))) if len(s60) > 1 else np.array([np.nan])
    if np.isfinite(b).all():
        rows.append(("Q4", f"spin {SPINS[j]}, mean S60(1 Gyr) {s60[:, j].mean():.3f}: share of variance between solutions {icc(s60[:, j])[0]:.3f}, lower bound {interval(b)[0]:.3f}, needed above 0.05", verdict(interval(b)[0] > 0.05)))
    else:
        rows.append(("Q4", f"spin {SPINS[j]}, mean S60(1 Gyr) {s60[:, j].mean():.3f}: no variance to divide", "UNDECIDED"))
    return rows, q1, q2


def interval_inf(v):
    """Percentile interval of values that may be infinite: order statistics, no interpolation."""
    s = np.sort(v)
    return s[int(0.025 * len(s))], s[min(int(np.ceil(0.975 * len(s))), len(s) - 1)]


gyr = lambda t: "not reached" if np.isinf(t) else f"{t / 1000:.2f} Gyr"


def part(d, keep):
    return {k: {a: b[keep] for a, b in v.items()} if k == "t" else v if k in ("eps0", "psi0") else v[keep] for k, v in d.items()}


def ks(a, b):
    c = np.sort(np.concatenate([a, b]))
    return float(abs(np.searchsorted(np.sort(a), c, "right") / len(a) - np.searchsorted(np.sort(b), c, "right") / len(b)).max())


def tables(runs, gates):
    d = runs["base"]
    w = boot(len(d["seen"]))
    ci = lambda s: "{:.3f} ({:.3f} to {:.3f})".format(s.mean(), *interval(w @ s / w.shape[1]))
    rows, q1, q2 = decide(d)
    cuts = [f"{SETS['base'][i]} at {gyr(d['seen'][i])}" for i in np.flatnonzero(d["seen"] < 4500)]
    text = ["# Tables: moonless-obliquity-gyr\n", f"32 solutions, 180 starts each per spin rate. Solutions cut because an eccentricity passed 0.4: {', '.join(cuts) or 'none'}.\n",
            "## T1 Decisions\n", table(("ID", "Result", "Decision"), rows)]
    text += ["## T2 Share of the starts above 60 and 85 deg, mean over the solutions and 95 percent interval\n",
             table(("Spin", "Level", *(f"{m / 1000:g} Gyr" for m in (250, 1000, 2000, 4500))),
                   [(s, v, *(ci(share(d, v, m)[:, j]) for m in (250, 1000, 2000, 4500))) for v in (60, 85) for j, s in enumerate(SPINS)])]
    text += ["## T3 First passage: Kaplan-Meier quartiles\n",
             table(("Spin", "Level", "25 percent", "Median", "75 percent"), [(s, v, *(gyr(km(d["t"][v][:, j], d["seen"], q=q)[0]) for q in (0.25, 0.5, 0.75))) for v in (60, 65, 70, 85) for j, s in enumerate(SPINS)])]
    rng = lambda j, k: (d["hi"] - d["lo"])[d["seen"] >= MARKS[k], j, :, k].ravel()
    cell = lambda x: "none" if len(x) == 0 else "{:.1f} / {:.1f} / {:.1f} / {:.3f}".format(np.median(x), np.percentile(x, 99), x.max(), (x <= WIDE).mean())
    text += [f"## T4 Range covered (deg): median / 99 percent / largest / share at most {WIDE:.2f}\n",
             table(("Spin", "0.25 Gyr", "1 Gyr", "2 Gyr", "4 Gyr"), [(s, *(cell(rng(j, k)) for k in range(4))) for j, s in enumerate(SPINS)])]

    def var(j, v, T):
        p = share(d, v, T)[d["seen"] >= T, j]
        if len(p) < 2:
            return "fewer than two solutions"
        b = icc(p, boot(len(p)))
        return f"{icc(p)[0]:.3f} ({interval(b)[0]:.3f} to {interval(b)[1]:.3f}); shares {p.min():.3f} to {p.max():.3f}" if np.isfinite(b).all() else f"none; shares {p.min():.3f} to {p.max():.3f}"
    text += ["## T5 Share of variance between solutions, without those cut before the time named\n", table(("Spin", "S60(1 Gyr)", "S60(4.5 Gyr)", "S85(4.5 Gyr)"), [(s, var(j, 60, 1000.0), var(j, 60, 4500.0), var(j, 85, 4500.0)) for j, s in enumerate(SPINS)])]
    text += ["## T6 Gates and numerical control\n", table(("Gate", "Value", "Result"), [(g["id"], g["value"], verdict(g["pass"])) for g in gates])]
    h, b = runs["half-step"], part(d, [SETS["base"].index(n) for n in SETS["half-step"]])
    text += ["Half the step, two solutions: shares at 4.5 Gyr, and the Kolmogorov-Smirnov distance of the largest obliquity.\n",
             table(("Spin", "Solution", "S60", "S60, half step", "S85", "S85, half step", "Distance"),
                   [(s, n, *(f"{share(x, v, 4500.0)[i, j]:.3f}" for v in (60, 85) for x in (b, h)), "cut" if h["seen"][i] < 4500 else f"{ks(b['hi'][i, j, :, 4], h['hi'][i, j, :, 4]):.3f}")
                    for j, s in enumerate(SPINS) for i, n in enumerate(SETS["half-step"])])]
    e = part(d, [SETS["base"].index(n) for n in SETS["epoch-5"]])
    text += ["## Robustness, not used for the decisions\n", "Later starts, eight solutions: mean S60 / S85 at 4.5 Gyr.\n",
             table(("Spin", "base", "5 Myr later", "10 Myr later", "15 Myr later"), [(s, *("{:.3f} / {:.3f}".format(*(share(x, v, 4500.0)[:, j].mean() for v in (60, 85))) for x in (e, *(runs[f"epoch-{k}"] for k in (5, 10, 15))))) for j, s in enumerate(SPINS)])]
    text += ["Q1 with other levels and limits: spin rates that meet it.\n", table(("Level", "limit 0.001", "limit 0.01", "limit 0.05"), [(v, *(q1(v, x) for x in (0.001, 0.01, 0.05))) for v in (80, 84, 85)])]
    text += ["Q2 with other levels.\n", table(("Result", "Decision"), [q2(v) for v in (60, 70)])]
    text += ["The two halves of the panel, every second solution.\n", table(("Half", "ID", "Result", "Decision"), [(k + 1, *r) for k in (0, 1) for r in decide(part(d, slice(k, None, 2)))[0]])]
    return "\n".join(text)


def main(data, manifest, out):
    data, manifest, out = Path(data), Path(manifest), Path(out)
    m = json.loads((manifest / f"{SLUG}-manifest.json").read_text(encoding="utf8"))
    g = json.loads((manifest / f"{SLUG}-gates.json").read_text(encoding="utf8"))
    assert sorted((c["run"], c["solution"]) for c in m["chunks"]) == sorted((r, n) for r, s in SETS.items() for n in s) and all(c["failed"] == 0 for c in m["chunks"])
    for c in m["chunks"]:
        for end, key in ((".tsv", "sha256"), ("-density.tsv", "density_sha256")):
            assert hashlib.sha256((data / f"{SLUG}-{c['run']}-{c['solution']}{end}").read_bytes()).hexdigest() == c[key], (c["run"], c["solution"], key)
    assert g["preregistration_sha256"] == m["preregistration_sha256"]
    runs = {r: load(data, r, s) for r, s in SETS.items()}
    text = tables(runs, g["gates"])
    out.mkdir(parents=True, exist_ok=True)
    d, w = runs["base"], boot(32)
    with open(out / f"{SLUG}-curves.tsv", "w", newline="\n") as f:
        f.write("level\tspin\tgyr\tmean\tlower\tupper\n")
        for v in (60, 85):
            for T in range(0, 4501, 50):
                s = share(d, v, T)
                f.writelines(f"{v}\t{SPINS[j]}\t{T / 1000}\t{s[:, j].mean():.6g}\t{lo:.6g}\t{hi:.6g}\n" for j in range(8) for lo, hi in [interval(w @ s[:, j] / 32)])
    with open(out / f"{SLUG}-solutions.tsv", "w", newline="\n") as f:
        f.write("solution\tspin\tS85\n")
        f.writelines(f"{n}\t{SPINS[j]}\t{x:.6g}\n" for n, row in zip(NAMES, share(d, 85, 4500.0)) for j, x in enumerate(row))
    (out / f"{SLUG}-tables.md").write_text(text, encoding="utf8", newline="\n")
    return text


def self_check(keep=None):
    """Artificial files with a known answer, through the whole path from the files to the decisions."""
    rng = np.random.default_rng(1)
    # exponential passages, one rate per solution: median of 65 deg at spin 1.22 near 2 Gyr; 85 deg reached at five spin rates; p315 cut at 1.5 Gyr
    def write(root, scale, spread, reach, width):
        chunks = []
        for run, names in SETS.items():
            for name in names:
                seen = 1500.0 if name == "p315" else 4500.0
                rate = np.log(2) / scale * np.exp(spread * np.random.default_rng(abs(PANEL[NAMES.index(name)])).normal())
                rows = []
                for j, s in enumerate(SPINS):
                    base = rng.exponential(1 / rate, 180)
                    t = np.column_stack([base * f for f in (0.9, 1.0, 1.1)] + [np.where(reach[j], base * f, np.inf) for f in (1.2, 1.3, 1.4)])
                    t[t > seen] = np.nan
                    hi = np.where(np.array(MARKS) <= seen, 10 + width, np.nan) * np.ones((180, 1))
                    lo = np.where(np.array(MARKS) <= seen, 10.0, np.nan) * np.ones((180, 1))
                    st = [(e, p) for e in range(1, 46) for p in (0, 90, 180, 270)]
                    rows += [[name, s, *st[i], *t[i], *lo[i], *hi[i]] for i in range(180)]
                meta = dict(run=run, solution=name, failed=0, seen_myr=seen)
                body = f"# {json.dumps(meta)}\nhead\n" + "".join("\t".join(str(c) for c in r) + "\n" for r in rows)
                path = root / f"{SLUG}-{run}-{name}.tsv"
                path.write_bytes(body.encode())
                (root / f"{SLUG}-{run}-{name}-density.tsv").write_bytes(b"x")
                chunks.append({**meta, "sha256": hashlib.sha256(body.encode()).hexdigest(), "density_sha256": hashlib.sha256(b"x").hexdigest()})
        (root / f"{SLUG}-manifest.json").write_text(json.dumps(dict(chunks=chunks, preregistration_sha256="x")))
        (root / f"{SLUG}-gates.json").write_text(json.dumps(dict(gates=[dict(id="G1", value="artificial", **{"pass": True})], preregistration_sha256="x")))
    line = lambda text, k: next(r for r in text.split("\n") if r.startswith(f"| {k} |"))
    with tempfile.TemporaryDirectory() as tmp:
        root = Path(tmp)
        write(root, 2000.0, 0.8, np.arange(8) < 5, 40.0)
        yes = main(root, root, root)
        if keep:
            main(root, root, Path(keep))
        write(root, 40_000.0, 0.0, np.arange(8) < 3, 60.0)
        no = main(root, root, root)
        damaged = root / f"{SLUG}-base-p15.tsv"
        damaged.write_bytes(damaged.read_bytes().replace(b"10.0", b"10.1", 1))
        try:
            main(root, root, root)
        except AssertionError:
            pass
        else:
            raise SystemExit("a changed file was accepted")
    assert "at 5 of 8" in line(yes, "Q1") and "PASS" in line(yes, "Q1") and "PASS" in line(yes, "Q2") and "31 solutions" in line(yes, "Q3") and "PASS" in line(yes, "Q3") and "PASS" in line(yes, "Q4")
    assert "p315 at 1.50 Gyr" in yes
    assert "at 3 of 8" in line(no, "Q1") and "FAIL" in line(no, "Q1") and "FAIL" in line(no, "Q2") and "FAIL" in line(no, "Q3") and "FAIL" in line(no, "Q4")
    def verdicts(scale, seen):
        """Decisions Q2, Q3 and Q4 for one passage rate in all solutions and the given time seen per solution."""
        x = np.sort(np.random.default_rng(2).exponential(scale / np.log(2), (32, 8, 180)), axis=2)
        x[x > seen[:, None, None]] = np.inf
        flat = np.zeros((32, 8, 180, 5))
        return [r[2] for r in decide(dict(t={v: x for v in LEVELS}, lo=flat, hi=flat, seen=seen))[0][1:]]
    full = np.full(32, 4500.0)
    assert verdicts(300.0, full)[0] == "FAIL" and verdicts(5800.0, full)[0] == "UNDECIDED" and verdicts(12_000.0, full)[0] == "FAIL" and verdicts(12_000.0, np.full(32, 4400.0))[0] == "UNDECIDED"
    assert verdicts(2000.0, full) == ["PASS", "PASS", "FAIL"] == verdicts(2000.0, np.r_[np.full(6, 100.0), full[6:]])   # early cuts are no variance
    assert verdicts(2000.0, np.full(32, 3900.0))[1] == "UNDECIDED" and verdicts(2000.0, np.full(32, 900.0))[2] == "UNDECIDED"
    # the estimators against closed forms and slow versions
    t = np.array([[1.0, 2.0, np.inf, 4.0], [3.0, np.inf, np.inf, 1.0]])
    seen = np.array([10.0, 2.5])                                     # the second solution is cut at 2.5: its passage at 3 cannot be seen
    t[1, 0] = np.inf
    # at risk 8: two passages at 1 (3/4), one at 2 (5/6), then three cut at 2.5, one passage at 4 among 2 (1/2): 0.3125
    assert km(t, seen, q=0.5)[0] == 4.0 and km(t, seen, q=0.3)[0] == 2.0 and np.isinf(km(t, seen, q=0.7)[0]) and np.isclose(km(t, seen, q=None)[0], 1 - 0.3125)
    x = rng.exponential(1000.0, (32, 180))
    assert np.isclose(km(x, np.full(32, np.inf))[0], np.sort(x.ravel())[2879])
    w = boot(32)[:5]
    assert all(np.isclose(km(x, np.full(32, np.inf), w[i : i + 1])[0], np.sort(np.repeat(x, w[i], axis=0).ravel())[2879]) for i in range(5))
    y = rng.random((32, 180)) < rng.random((32, 1))                  # analysis of variance written out
    msb = 180 * y.mean(1).var(ddof=1)
    msw = ((y - y.mean(1, keepdims=True)) ** 2).sum() / (32 * 179)
    assert np.isclose(icc(y.mean(1))[0], (msb - msw) / (msb + 179 * msw))
    print(yes, "\nself-check passed")


if __name__ == "__main__":
    self_check(*sys.argv[2:]) if sys.argv[1] == "self-check" else print(main(*sys.argv[1:]))
