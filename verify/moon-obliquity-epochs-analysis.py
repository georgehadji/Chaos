"""Study moon-obliquity-epochs, stage 04: tables and decisions of the frozen preregistration.

python verify/moon-obliquity-epochs-analysis.py <data directory> <manifest directory> <output directory> [<La2010a file>]
python verify/moon-obliquity-epochs-analysis.py self-check

Reads the run tables; writes <slug>-tables.md and <slug>-zones.tsv (one row per run, case, epoch and psi0).
With the orbit file it adds T6 to T8, which are exploratory and were written after the run.
"""
import hashlib
import importlib.util
import json
import sys
from pathlib import Path

import numpy as np

SLUG = "moon-obliquity-epochs"
_spec = importlib.util.spec_from_file_location("parent", Path(__file__).with_name("moon-obliquity-analysis.py"))
parent = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(parent)
CASES, table = parent.CASES, parent.table
PSI = (0.0, 90.0, 180.0, 270.0)
BEAT = 1296000 / (26.348 - 18.848) / 1000  # kyr
LEVELS = (20, 25, 30)
NONE = 45.0
COLS = ("run", "case", "epoch", "psi0", "zones", "lower", "upper", "chaotic", *(f"entry{v}" for v in LEVELS))


def reduce(run, t):
    """One row per case, epoch and psi0: main zone, share of chaotic starts, lowest eps0 with max - min above each level."""
    rows = []
    for case in CASES:
        c = parent.take(t, case=case)
        for epoch in sorted(set(c["epoch"]), reverse=True):
            for psi in sorted(set(c["psi0"])):
                q = parent.take(c, epoch=epoch, psi0=psi)
                assert (np.diff(q["eps0"]) > 0).all() and all(np.isfinite(q[k]).all() for k in ("min", "max", "p1", "p2"))
                flag = parent.chaotic(q)
                z = parent.zones(q["eps0"], flag)
                width = q["max"] - q["min"]
                first = [float(q["eps0"][np.argmax(width > v)]) if (width > v).any() else np.nan for v in LEVELS]
                rows.append((run, case, epoch, psi, len(z), *parent.main_zone(z), float(flag.mean()), *first))
    return rows


def rules(tol=0.0):
    within = lambda x, a, b: (x >= a - tol) & (x <= b + tol)
    return {"P1": ("moon", lambda lo, up: within(lo, 55, 65) & within(up, 85, 95)),
            "P2": ("1.22", lambda lo, up: (lo <= 5 + tol) & within(up, 75, 90)),
            "P3": ("1.6", lambda lo, up: within(up, 80, 90))}


def r2(phase, y):
    """Coefficient of determination of y on 1, cos and sin of the phase; y may hold several columns."""
    X = np.column_stack([np.ones_like(phase), np.cos(phase), np.sin(phase)])
    res = y - X @ np.linalg.lstsq(X, y, rcond=None)[0]
    tot = ((y - y.mean(0)) ** 2).sum(0)
    return np.where(np.ptp(y, axis=0) > 0, 1 - (res**2).sum(0) / np.where(tot > 0, tot, 1), 0.0)  # a constant column explains nothing


def beat_test(epochs, y, period, n=10000, seed=174):
    phase = 2 * np.pi * epochs / period
    stat = r2(phase, y).mean()
    rng = np.random.default_rng(seed)
    null = np.array([r2(phase, y[rng.permutation(len(y))]).mean() for _ in range(n)])
    return stat, (1 + (null >= stat).sum()) / (n + 1)


def decide(rows):
    """Decisions and tables from the reduced rows of run `epochs`."""
    a = {k: np.array([r[i] for r in rows]) for i, k in enumerate(COLS)}
    get = lambda col, case, psi: a[col][(a["case"] == case) & (a["psi0"] == psi)]
    epochs = get("epoch", "moon", 0.0)
    n = len(epochs)
    count = lambda p, psi=0.0, tol=0.0: int(rules(tol)[p][1](get("lower", rules()[p][0], psi), get("upper", rules()[p][0], psi)).sum())
    entry = lambda v: np.column_stack([get(f"entry{v}", "1.6", p) for p in PSI])
    small = lambda v: int((entry(v) <= 6 + 1e-9).any(1).sum())
    e30 = get("entry30", "1.6", 0.0)
    h4c = int(((e30 >= 2 - 1e-9) & (e30 <= 6 + 1e-9)).sum())
    y = np.where(np.isnan(entry(25)), NONE, entry(25))
    stat, p = beat_test(epochs, y, BEAT)
    verdict = lambda ok: "PASS" if ok else "FAIL"
    need, need4 = int(np.ceil(0.9 * n)), int(np.ceil(0.25 * n))
    dec = [(k, f"{count(k)} of {n} epochs, needed {need}", verdict(count(k) >= need)) for k in ("P1", "P2", "P3")]
    dec += [("P4", f"{small(25)} of {n} epochs, needed {need4}; with 20 deg {small(20)}, with 30 deg {small(30)}; rule of H4c at psi0 = 0: {h4c}", verdict(small(25) >= need4)),
            ("P5", f"R2 {stat:.3f}, p {p:.4f}; no entry in {int(np.isnan(entry(25)).sum())} of {4 * n} runs, entry above {NONE:.0f} deg in {int((entry(25) > NONE).sum())}", verdict(stat >= 0.5 and p < 0.01))]
    lims = (int(np.ceil(0.8 * n)), need, int(np.ceil(0.95 * n)))
    t2 = [(k, f"{psi:.0f}", *(count(k, psi, tol) for tol in (-1.0, 0.0, 1.0)), *(verdict(count(k, psi) >= v) for v in lims)) for k in ("P1", "P2", "P3") for psi in PSI]
    qs = (0, 10, 50, 90, 100)
    t3 = [(c, f"{psi:.0f}", col, int(np.isnan(get(col, c, psi)).sum()), *(f"{v:.1f}" for v in np.nanpercentile(get(col, c, psi), qs))) for c in CASES for psi in PSI for col in ("lower", "upper")]
    t5 = [(f"{q:.1f}", *(f"{v:.3f}" for v in r2(2 * np.pi * epochs / q, y)), f"{beat_test(epochs, y, q, 2000)[0]:.3f}", f"{beat_test(epochs, y, q, 2000)[1]:.4f}")
          for q in (BEAT, BEAT - 1, BEAT + 1, 0.9 * BEAT, 1.1 * BEAT, 100.0, 250.0, 400.0)]
    phase = 2 * np.pi * epochs / BEAT
    t6 = []
    for c in CASES:
        for col in ("lower", "upper", "chaotic"):
            v = np.column_stack([get(col, c, q) for q in PSI])
            ok = ~np.isnan(v).any(1)
            fit = r2(phase[ok], v[ok]) if ok.sum() > 10 else np.full(4, np.nan)
            t6.append((c, col, int(ok.sum()), *(f"{x:.3f}" for x in fit), f"{fit.mean():.3f}"))
    return "\n".join(["## T1 Decisions\n", table(("ID", "Result", "Verdict"), dec),
                      "## T2 Epochs that pass each rule\n\nTolerance changed by -1, 0 and +1 deg; verdict with 80, 90 (the plan) and 95 percent of the epochs.\n",
                      table(("Rule", "psi0", "-1 deg", "plan", "+1 deg", *(f"needs {v}" for v in lims)), t2),
                      "## T3 Edges of the main zone over the epochs, deg\n", table(("Case", "psi0", "Edge", "No zone", "min", "10 %", "median", "90 %", "max"), t3),
                      "## T5 Regression on the phase of a period, spin 1.6, entry above 25 deg\n", table(("Period, kyr", *(f"R2, psi0 {q:.0f}" for q in PSI), "mean", "p"), t5),
                      "Regression of every zone edge on the phase of the beat, epochs with a zone at all four psi0. The share of chaotic starts is exploratory.\n",
                      table(("Case", "Quantity", "Epochs", *(f"R2, psi0 {q:.0f}" for q in PSI), "mean"), t6)])


def line_phase(t, z, nu, epoch, sd=200.0):
    """Phase at `epoch` (kyr) of the line `nu` (arcsec/yr) of z(t), by demodulation with a Gaussian window."""
    w = np.exp(-0.5 * ((t - epoch) / sd) ** 2) * (np.abs(t - epoch) <= 4 * sd)
    return np.angle((w * z * np.exp(-2j * np.pi * nu * (t - epoch) / 1296)).sum())


def explore(rows, orbit):
    """T6 to T8: not in the frozen plan."""
    a = {k: np.array([r[i] for r in rows]) for i, k in enumerate(COLS)}
    grid = lambda col, case: np.column_stack([a[col][(a["case"] == case) & (a["psi0"] == p)] for p in PSI])
    epochs = a["epoch"][(a["case"] == "moon") & (a["psi0"] == 0)]
    entry = grid("entry25", "1.6")
    assert not np.isnan(entry).any()
    t6 = [(k, *(int(v) for v in ok.sum(0)), int(ok.all(1).sum()), int((~ok).all(1).sum())) for k, (case, f) in rules().items() for ok in [f(grid("lower", case), grid("upper", case))]]
    kinds = (entry.min(1), entry.mean(1), entry.max(1))
    t7 = [(f"{q:.1f}", *(f"{float(r2(2 * np.pi * epochs / q, y[:, None])[0]):.3f}" for y in kinds), f"{beat_test(epochs, entry.min(1)[:, None], q, 2000)[1]:.4f}")
          for q in (BEAT, BEAT - 1, BEAT + 1, 0.9 * BEAT, 1.1 * BEAT, 100.0, 250.0, 400.0)]
    o = np.loadtxt(orbit, usecols=(0, 5, 6), max_rows=20001)  # kyr, sin(i/2) cos and sin of the node
    z = o[:, 1] + 1j * o[:, 2]
    s3, s6 = (np.array([line_phase(o[:, 0], z, nu, e) for e in epochs]) for nu in (-18.848, -26.348))

    def design(idx, lines, sign=1):
        ph = [(v[idx][:, None] + sign * np.deg2rad(PSI)).ravel() for v in lines]
        return np.column_stack([np.ones(len(ph[0]))] + [g(x) for x in ph for g in (np.cos, np.sin)])

    def score(fit, test, y, lines, sign=1):
        c = np.linalg.lstsq(design(fit, lines, sign), y[fit].ravel(), rcond=None)[0]
        v = y[test].ravel()
        return 1 - ((v - design(test, lines, sign) @ c) ** 2).sum() / ((v - v.mean()) ** 2).sum()

    every, even, odd = np.arange(60), np.arange(0, 60, 2), np.arange(1, 60, 2)
    t8 = []
    for name, y in [("entry, 1.6", entry)] + [(f"{col} edge, {c}", grid(col, c)) for c in CASES for col in ("lower", "upper")]:
        full = (score(every, every, y, l, s) for l, s in (((s3,), 1), ((s6,), 1), ((s3, s6), 1), ((s3, s6), -1)))
        t8.append((name, *(f"{v:.3f}" for v in full), f"{score(even, odd, y, (s3, s6)):.3f}", f"{score(odd, even, y, (s3, s6)):.3f}"))
    return "\n".join(["## T6 Exploratory: rule and initial angle\n\nEpochs that pass at each psi0, at all four, and at none.\n", table(("Rule", *(f"psi0 {q:.0f}" for q in PSI), "all four", "none"), t6),
                      "## T7 Exploratory: entry of T5, first combined over the four psi0 of an epoch, against the phase of a period\n\nR2 of the regression of P5 on the lowest, the mean and the highest entry; p for the lowest, 2000 permutations.\n",
                      table(("Period, kyr", "lowest", "mean", "highest", "p, lowest"), t7),
                      "## T8 Exploratory: angle between the start and the orbital lines s3 and s6\n\nR2 of the regression of the 240 runs on cos and sin of (phase of the line at the epoch + psi0). Phases from the orbit file. \"Sign changed\" uses (phase - psi0) as a control. Last columns: fitted on 30 alternate epochs, tested on the other 30.\n",
                      table(("Quantity", "s3", "s6", "s3 and s6", "sign changed", "tested on odd", "tested on even"), t8)])


def main(data, run_dir, out, orbit=None):
    data, out = Path(data), Path(out)
    m = json.loads((Path(run_dir) / f"{SLUG}-manifest.json").read_text(encoding="utf8"))
    for name, digest in m["files"].items():
        assert hashlib.sha256((data / name).read_bytes()).hexdigest() == digest, name
    assert len(m["chunks"]) == 4 + 960 + 24 and all(c["failed"] == 0 for c in m["chunks"])
    t = {}
    for run in ("j2000", "epochs", "half-step"):
        t[run] = parent.read(data / f"{SLUG}-{run}.tsv")
    red = {run: reduce(run, v) for run, v in t.items()}
    text = [f"# Tables: study {SLUG}\n", f"Generated by `verify/{SLUG}-analysis.py` from run commit `{m['git_sha'][:10]}`. Epochs in kyr from J2000, angles in deg.\n", decide(red["epochs"])]
    key = {r[1:4]: r for r in red["epochs"]}
    show = lambda x: "none" if np.isnan(x) else f"{x:.1f}"
    by_case = {case: f for case, f in rules().values()}
    passes = lambda r: "no rule" if r[1] not in by_case else "yes" if by_case[r[1]](r[5], r[6]) else "no"
    text += ["## T4 Numerical control: half the step\n", table(("Case", "Epoch", "Rule", "Rule, half step", "Zone", "Zone, half step", "Entry 25", "Entry 25, half step"),
             [(r[1], int(r[2]), passes(key[r[1:4]]), passes(r), *(f"{show(q[5])} to {show(q[6])}" for q in (key[r[1:4]], r)), *(show(q[9]) for q in (key[r[1:4]], r))) for r in red["half-step"]])]
    if orbit:
        text.append(explore(red["epochs"], orbit))
    out.mkdir(parents=True, exist_ok=True)
    (out / f"{SLUG}-tables.md").write_text("\n".join(text), encoding="utf8", newline="\n")
    with open(out / f"{SLUG}-zones.tsv", "w", newline="\n") as f:
        f.write("\t".join(COLS) + "\n")
        f.writelines("\t".join(r if isinstance(r, str) else f"{r:.6g}" for r in row) + "\n" for run in red for row in red[run])
    print("\n".join(text))


def self_check():
    """Artificial data with a known answer: planted zones and entries, a planted beat, and noise without one."""
    eps, rng = np.arange(1701) / 10, np.random.default_rng(1)
    ep = -np.sort(rng.uniform(400, 14000, 60).round())
    def fake(planted):
        cols = {k: [] for k in ("epoch", "case", "eps0", "psi0", "min", "max", "p1", "p2")}
        for i, t in enumerate(ep):
            for case, (lo, up) in (("moon", (57 if i < 50 else 50, 90)), ("1.0", (30, 80)), ("1.22", (0, 85)), ("1.6", (20, 85 if i < 54 else 70))):
                for psi in PSI:
                    e = 8 + 5 * np.cos(2 * np.pi * t / BEAT) if planted else rng.uniform(3, 13)
                    ch = (eps >= lo) & (eps <= up)
                    new = dict(epoch=np.full(1701, t), case=np.full(1701, case), eps0=eps, psi0=np.full(1701, psi), min=np.zeros(1701), max=np.where(eps >= e, 27.0, 10.0), p1=np.zeros(1701), p2=ch * 1.0)
                    for k in cols:
                        cols[k].append(new[k])
        return {k: np.concatenate(v) for k, v in cols.items()}
    text = decide(reduce("epochs", fake(True)))
    line = lambda s, k: next(l for l in s.split("\n") if l.startswith(f"| {k} |"))
    want = int((8 + 5 * np.cos(2 * np.pi * ep / BEAT) <= 6.0).sum())
    assert "50 of 60" in line(text, "P1") and "FAIL" in line(text, "P1")
    assert "60 of 60" in line(text, "P2") and "PASS" in line(text, "P2")
    assert "54 of 60" in line(text, "P3") and "PASS" in line(text, "P3")
    assert f"{want} of 60" in line(text, "P4") and "with 30 deg 0; rule of H4c at psi0 = 0: 0" in line(text, "P4") and "PASS" in line(text, "P4")
    assert "PASS" in line(text, "P5") and "FAIL" in line(decide(reduce("epochs", fake(False))), "P5")
    assert (r2(np.linspace(0, 9, 20), np.full((20, 2), 45.0)) == 0).all()
    print("self-check passed\n", text)


if __name__ == "__main__":
    self_check() if sys.argv[1:] == ["self-check"] else main(*sys.argv[1:])
