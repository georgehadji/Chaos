"""Study time-series-estimators: settings and limits from the calibration, and the decisions H1 to H4b.

    python verify/time-series-estimators-analysis.py selftest
    python verify/time-series-estimators-analysis.py select <calibration.tsv> <settings.json> [<calibration-regular.tsv>]
    python verify/time-series-estimators-analysis.py decide <settings.json> <accuracy.tsv> [<labels.tsv>...] [--out <decisions.json>]
    python verify/time-series-estimators-analysis.py robust <decisions.json of the run> <decisions.json of a robustness table>...

The labels of robustness run R5 hold only Rosenstein and Kantz: `decide` needs the labels of the run beside them.
`select` and `decide` read a table only if a manifest beside it is complete and names the checksum of the table. Tables T1 to
T7 are keys of the JSON files: T6 of the settings file, the others of the decisions.
Rules: the preregistration, sections "Hypotheses" and "Metrics". Reads the tables of verify/time-series-estimators.jl.
"""
import csv
import hashlib
import json
import sys
import tempfile
from collections import Counter, defaultdict
from math import inf, log, sqrt
from pathlib import Path

import numpy as np

METHODS = ("wolf", "rosenstein", "kantz", "eckmann-ruelle")
LENGTHS = (512, 2048, 8192)
TOLERANCE = 0.25            # on e: H1 and "success" of H3
ERROR_RATE = 0.20           # H4a (regular orbits), H4b
SHARED, SHARED_12 = 1 - 0.05 / 4, 1 - 0.05 / 12
SAMPLES, SEED = 10_000, 8001
REFITTED = ("whole-range", "without-1.3", "without-1.9", "without-2.9", "without-4.6", "without-9.3")   # own settings and limits
PARTS = ("accuracy", "observable", "window", "later", *REFITTED)     # the run, then R1 to R5


def sha(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def manifest(path, settings=None):
    """The complete manifest that names this table by checksum; stops the program if there is none."""
    path = Path(path)
    for p in path.parent.glob("*-manifest.json"):
        m = json.loads(p.read_text(encoding="utf-8"))
        if m["complete"] and m["files"].get(path.name) == sha(path):
            if settings and m["settings_sha256"] != sha(settings):
                sys.exit(f"{path.name} was computed with other settings than {settings}")
            return {k: m[k] for k in ("mode", "git_sha", "frozen", "preregistration_sha256", "settings_sha256")}
    sys.exit(f"no complete manifest names {path.name} with its checksum: no decision")


def read(path):
    with open(path, encoding="utf-8", newline="") as f:
        rows = list(csv.DictReader(f, delimiter="\t"))
    for r in rows:
        for k in ("N", "orbit", "setting", "sticky"):
            r[k] = int(r[k])
        for k in ("cell", "noise", "lambda_T", "estimate"):
            r[k] = float(r[k])
        r["surrogates"] = [float(x) for x in r["surrogates"].split(",") if x]
        r["spectrum_errors"] = [float(x) for x in r["spectrum_errors"].split(",") if x]
        abstained = r["estimate"] != r["estimate"]
        if abstained != bool(r["reason"]) or any(abs(x) == inf for x in (r["estimate"], *r["surrogates"])):
            raise ValueError(f"{path}: a value is not finite: {r['set']} {r['cell']} orbit {r['orbit']} N {r['N']} {r['method']}")
        r["e"] = 1.0 if abstained else min(1.0, abs(r["estimate"] - r["lambda_T"]) / r["lambda_T"])
        r["value"] = 0.0 if abstained else r["estimate"]
        r["abstained"] = abstained
    return rows


def delta(r):
    return sqrt(1 / r["N"] + r["noise"] ** 2)


def range_steps(r):
    return log(1 / delta(r)) / r["lambda_T"]


RULES = {"A": lambda r: range_steps(r), "lambda": lambda r: -r["lambda_T"], "delta": lambda r: -delta(r)}   # success above a limit


def balanced(predicted, success):
    if success.all() or not success.any():
        return float("nan")
    return (predicted[success].mean() + (~predicted[~success]).mean()) / 2


def best_limit(x, success):
    """Limit on x with the largest balanced accuracy of 'success if x > limit'; the lowest one at a tie."""
    if success.all() or not success.any():
        return None
    v = np.unique(x)
    cuts = (v[1:] + v[:-1]) / 2
    if not len(cuts):
        return None
    return float(cuts[int(np.argmax([balanced(x > c, success) for c in cuts]))])


def select(rows, whole=False):
    """One setting per method and length, and the limits of H3, from the chaotic calibration rows.

    With `whole`, Rosenstein and Kantz choose among the slopes over the whole range (settings 25 to 48, robustness run R5).
    """
    rows = [r for r in rows if not r["sticky"] and (r["setting"] > 24) == (whole and r["method"] in ("rosenstein", "kantz"))]
    out = {"settings": {}, "limits": {}, "score": {}, "T6": []}
    for m in METHODS:
        out["settings"][m], out["score"][m] = {}, {}
        for n in LENGTHS:
            cells = defaultdict(list)
            for r in rows:
                if r["method"] == m and r["N"] == n:
                    cells[r["setting"], r["cell"], r["noise"]].append(r["e"])
            mean, good = defaultdict(list), defaultdict(list)
            for (s, cell, noise), e in sorted(cells.items()):
                mean[s].append(np.median(e))
                good[cell, noise].append(np.median(e) <= TOLERANCE)
            out["T6"] += [{"method": m, "N": n, "cell": c, "noise": z, "share of settings with median e <= 0.25": float(np.mean(v))} for (c, z), v in good.items()]
            score = {s: float(np.mean(v)) for s, v in mean.items()}
            best = min(score, key=lambda s: (round(score[s], 12), s))
            out["settings"][m][str(n)], out["score"][m][str(n)] = best, round(score[best], 4)
        used = [r for r in rows if r["method"] == m and r["setting"] == out["settings"][m][str(r["N"])]]
        good = np.array([r["e"] <= TOLERANCE for r in used])
        out["limits"][m] = {k: best_limit(np.array([f(r) for r in used]), good) for k, f in RULES.items()}
    out["constant"] = float(np.median([r["lambda_T"] for r in rows if r["method"] == METHODS[0] and r["setting"] == out["settings"][METHODS[0]][str(r["N"])]]))
    return out


def with_settings(rows, settings):
    """The rows computed with these settings; stops the program if an estimator has none at a length, or if a series comes twice."""
    out = [r for r in rows if r["setting"] == settings[r["method"]][str(r["N"])]]
    if {(r["method"], r["N"]) for r in out} != {(m, r["N"]) for m in METHODS for r in rows}:
        sys.exit("the rows do not hold every estimator with its chosen setting")
    if len({(r["method"], r["set"], r["cell"], r["orbit"], r["N"], r["noise"]) for r in out}) < len(out):
        sys.exit("a series is in the tables twice")
    return out


def lambda_min(rows):
    return {m: {str(n): float(np.percentile([r["value"] for r in rows if r["method"] == m and r["N"] == n], 95)) for n in LENGTHS} for m in METHODS}


def wilson(k, n, level=SHARED):
    from statistics import NormalDist
    z = NormalDist().inv_cdf((1 + level) / 2)
    p, d = k / n, 1 + z * z / n
    c, h = (p + z * z / (2 * n)) / d, z * sqrt(p * (1 - p) / n + z * z / (4 * n * n)) / d
    return p, c - h, c + h


def resample(cells, rng):
    """Bootstrap index matrix (SAMPLES x orbits), stratified by coupling."""
    cells = np.asarray(cells)
    return np.concatenate([rng.choice(np.flatnonzero(cells == c), (SAMPLES, int((cells == c).sum()))) for c in np.unique(cells)], axis=1)


def median_interval(x, cells, level=SHARED):
    x = np.asarray(x, float)
    b = np.median(x[resample(cells, np.random.default_rng(SEED))], axis=1)
    return float(np.median(x)), *(float(v) for v in np.quantile(b, [(1 - level) / 2, (1 + level) / 2]))


def verdict(supported, falsified):
    assert not (supported and falsified)
    return "SUPPORTED" if supported else "FALSIFIED" if falsified else "INCONCLUSIVE"


def clean_rows(rows):
    """Rows of the sets M and S without the lengths at which an orbit is sticky."""
    return [r for r in rows if r["set"] in ("M", "S") and not r["sticky"]]


def h1(rows):
    out = {}
    for m in METHODS:
        x = [r for r in rows if r["set"] == "M" and r["method"] == m and r["N"] == 8192 and r["noise"] == 0]
        e, cells = np.array([r["e"] for r in x]), np.array([r["cell"] for r in x])
        whole = median_interval(e, cells)
        each = {str(c): median_interval(e[cells == c], cells[cells == c], SHARED_12) for c in np.unique(cells)}
        ok = whole[2] <= TOLERANCE and all(v[0] <= TOLERANCE for v in each.values())
        bad = whole[1] > TOLERANCE or any(v[1] > TOLERANCE for v in each.values())
        out[m] = {"median e": whole, "by coupling": each, "abstained": float(np.mean([r["abstained"] for r in x])), "verdict": "passes" if ok else "fails" if bad else "open"}
    v = [out[m]["verdict"] for m in METHODS]
    return {"verdict": verdict(all(x == "passes" for x in v), "fails" in v), "methods": out}


def h2(rows, noise=0.03):
    e = {(r["method"], r["cell"], r["orbit"]): r["e"] for r in rows if r["set"] == "M" and r["N"] == 8192 and r["noise"] == noise}
    keys = sorted({k[1:] for k in e})
    out = {}
    for m in METHODS:
        if m != "kantz":
            out[m] = median_interval([e[m, *k] - e["kantz", *k] for k in keys], [k[0] for k in keys])
    good = all(v[0] >= 0.05 and v[1] > 0 for v in out.values())
    return {"verdict": verdict(good, any(v[2] < 0.05 for v in out.values())), "median e of kantz": float(np.median([e["kantz", *k] for k in keys])), "differences": out}


def h3(rows, limits):
    out = {}
    for m in METHODS:
        x = [r for r in rows if r["method"] == m]
        good = np.array([r["e"] <= TOLERANCE for r in x])
        share = float(good.mean())
        if min(share, 1 - share) < 0.10 or any(limits[m][k] is None for k in RULES):
            out[m] = {"success": share, "follows": "open", "why": "fewer than 10 percent successes or failures, or no limit"}
            continue
        hit = {k: np.array([f(r) > limits[m][k] for r in x]) for k, f in RULES.items()}
        point = {k: balanced(h, good) for k, h in hit.items()}
        orbits = sorted({(r["cell"], r["orbit"]) for r in x})
        index = {o: i for i, o in enumerate(orbits)}
        at = np.array([index[r["cell"], r["orbit"]] for r in x])
        count = lambda mask: np.bincount(at, weights=mask, minlength=len(orbits))
        take = resample([o[0] for o in orbits], np.random.default_rng(SEED))
        n1, n0 = count(good)[take].sum(1), count(~good)[take].sum(1)
        b = {k: (count(h & good)[take].sum(1) / n1 + count(~h & ~good)[take].sum(1) / n0) / 2 for k, h in hit.items()}
        q = [(1 - SHARED) / 2, (1 + SHARED) / 2]
        ba = (point["A"], *map(float, np.quantile(b["A"], q)))
        gain = (point["A"] - max(point["lambda"], point["delta"]), *map(float, np.quantile(b["A"] - np.maximum(b["lambda"], b["delta"]), q)))
        yes = ba[0] >= 0.80 and ba[1] >= 0.75 and gain[0] >= 0.05 and gain[1] > 0
        no = ba[2] < 0.80 or gain[2] < 0.05
        counts = {k: {"hit, success": int((h & good).sum()), "hit, failure": int((h & ~good).sum()), "no hit, success": int((~h & good).sum()),
                      "no hit, failure": int((~h & ~good).sum())} for k, h in hit.items()}
        out[m] = {"success": share, "counts": counts, "balanced accuracy": ba, "gain": gain, "rivals": {k: float(point[k]) for k in ("lambda", "delta")}, "follows": "yes" if yes else "no" if no else "open"}
    f = {m: out[m]["follows"] for m in METHODS}
    strict, curves = [f["wolf"], f["eckmann-ruelle"]], [f["rosenstein"], f["kantz"]]
    return {"verdict": verdict(all(x == "yes" for x in strict) and "yes" in curves, "no" in strict or all(x == "no" for x in curves)), "methods": out}


def h4(rows, minimum, n=8192):
    rows = [r for r in rows if r["N"] == n and not r["sticky"]]
    of = lambda m, s: [r for r in rows if r["method"] == m and r["set"] == s]
    above = lambda r: not r["abstained"] and r["estimate"] > minimum[r["method"]][str(n)]

    def outside(r):
        s = [0.0 if x != x else x for x in r["surrogates"]]
        return not r["abstained"] and (r["estimate"] > max(s) or r["estimate"] < min(s))

    share = lambda x, f: wilson(sum(map(f, x)), len(x))
    bad_spectrum = {s: float(np.mean([e > 0.05 for r in of(METHODS[0], s) for e in r["spectrum_errors"]])) for s in ("M", "R", "N1", "N2", "N3")}
    a, b = {}, {}
    for m in METHODS:
        regular = share(of(m, "R"), above)
        a[m] = {"N1 above lambda_min": share(of(m, "N1"), above), "R above lambda_min": regular, "decided": regular[0] <= ERROR_RATE}
        rates = {s: share(of(m, s), lambda r: (above(r) and outside(r)) != (s == "M")) for s in ("M", "R", "N2", "N3")}
        size = share(of(m, "N1"), outside)
        silent = {s: float(np.mean([x != x for r in of(m, s) for x in r["surrogates"]])) for s in ("M", "R", "N1", "N2", "N3")}
        ok, fail = all(v[2] <= ERROR_RATE for v in rates.values()), any(v[1] > ERROR_RATE for v in rates.values())
        valid = size[1] <= 0.05
        b[m] = {"error rates": rates, "size on N1": size if silent["N1"] <= 0.5 else "not measured", "verdict rests on": "surrogates" if silent["N1"] <= 0.5 else "range rule", "abstaining surrogates": silent, "test valid": valid,
                "size on M in random order": share(of(m, "M-shuffled"), outside),
                "verdict": "open" if not valid else "passes" if ok else "fails" if fail else "open"}
    da = [a[m]["decided"] for m in METHODS]
    va = verdict(all(da) and all(a[m]["N1 above lambda_min"][1] >= 0.5 for m in METHODS), any(d and a[m]["N1 above lambda_min"][2] < 0.5 for d, m in zip(da, METHODS)))
    vb = [b[m]["verdict"] for m in METHODS]
    vb = "INCONCLUSIVE" if any(v > 0.01 for s, v in bad_spectrum.items() if s != "R") else verdict("passes" in vb, all(x == "fails" for x in vb))
    t5 = [{"set": s, "method": m, "N": n, "series": len(x), "abstained": float(np.mean([r["abstained"] for r in x])), "(a)": share(x, above)[0], "(b)": share(x, outside)[0],
           "both": share(x, lambda r: above(r) and outside(r))[0], "abstaining surrogates": float(np.mean([v != v for r in x for v in r["surrogates"]]))} for s in ("M", "R", "N1", "N2", "N3", "M-shuffled") for m in METHODS for x in [of(m, s)]]
    return {"verdict": va, "methods": a}, {"verdict": vb, "T5": t5, "surrogates with spectrum error above 0.05": bad_spectrum, "methods": b}


def constant_answer(rows, constant):
    """The answer without information: e at the point of H1 (N = 8192, no noise), success over the points of H3."""
    e = [(r["set"], r["cell"], r["N"], r["noise"], min(1.0, abs(constant - r["lambda_T"]) / r["lambda_T"])) for r in rows if r["method"] == METHODS[0]]
    clean = [(c, v) for s, c, n, z, v in e if s == "M" and n == 8192 and z == 0]
    return {"answer": constant, "median e": float(np.median([v for _, v in clean])),
            "by coupling": {str(c): float(np.median([v for k, v in clean if k == c])) for c in sorted({k for k, _ in clean})},
            "success": float(np.mean([v[-1] <= TOLERANCE for v in e]))}


def errors_table(rows):
    """T2, and T7 for the sticky sets: median e, signed error and abstentions of every cell."""
    cells = defaultdict(list)
    for r in rows:
        cells[r["set"], r["cell"], r["method"], r["N"], r["noise"]].append(r)
    out = []
    for (s, c, m, n, z), x in sorted(cells.items()):
        signed = [(r["estimate"] - r["lambda_T"]) / r["lambda_T"] for r in x if not r["abstained"]]
        out.append({"set": s, "cell": c, "method": m, "N": n, "noise": z, "series": len(x), "median e": float(np.median([r["e"] for r in x])),
                    "median signed error": float(np.median(signed)) if signed else None, "abstained": float(np.mean([r["abstained"] for r in x])),
                    "reasons": dict(Counter(r["reason"] for r in x if r["abstained"]))})
    return out


def left_out(rows):
    """Series of M and S that are left out because the orbit is sticky at that length."""
    x = [r for r in rows if r["set"] in ("M", "S") and r["sticky"] and r["method"] == METHODS[0] and r["noise"] == 0]
    return [{"set": s, "cell": c, "N": n, "series": k} for (s, c, n), k in sorted(Counter((r["set"], r["cell"], r["N"]) for r in x).items())]


def one_study(sources):
    """Stops the program if tables of the dry run and of the study are mixed."""
    if len({s["mode"].startswith("dry") for s in sources}) != 1:
        sys.exit("tables of the dry run and of the study are mixed")


def robust(paths):
    """A verdict is robust when the run and all robustness tables that cover it agree; all of them must be there."""
    files = [json.loads(Path(p).read_text(encoding="utf-8")) for p in paths]
    runs = {r["part"]: r for r in files}
    one_study([s for r in files for s in r["source"]])
    if len(files) != len(PARTS) or set(runs) != set(PARTS) or {k for k, r in runs.items() if "H4b" in r} != {"accuracy", "whole-range"}:
        sys.exit("needed: the decisions of the run and of every robustness table once, with labels for the run and whole-range only")
    out = {}
    for h in ("H1", "H2", "H3", "H4a", "H4b"):          # H4a and H4b: only the run and R5
        v = {k: r[h]["verdict"] for k, r in runs.items() if h in r}
        out[h] = {"robust": len(set(v.values())) == 1, "verdicts": v}
    return out


def selftest():
    rng = np.random.default_rng(1)
    assert [k for k in range(121) if wilson(k, 120)[2] <= 0.20][-1] == 13 and [k for k in range(121) if wilson(k, 120)[1] > 0.20][0] == 35
    assert [k for k in range(121) if wilson(k, 120)[1] > 0.05][0] == 12
    x = np.array([1.0, 2, 3, 4]); assert best_limit(x, x > 2) == 2.5 and best_limit(x, x > 0) is None

    def row(s, m, cell, orbit, n, noise, lam, est, sur=()):
        gone = est != est
        return {"set": s, "method": m, "cell": cell, "orbit": orbit, "N": n, "noise": noise, "lambda_T": lam, "reason": "none" if gone else "", "estimate": est, "value": 0.0 if gone else est, "abstained": gone,
                "sticky": 0, "setting": 1, "surrogates": list(sur), "spectrum_errors": [0.001] * len(sur), "e": 1.0 if gone else min(1.0, abs(est - lam) / lam)}

    def world(works):       # works(method, row) tells whether the estimate is 5 or 80 percent off
        rows = []
        for s, cells in (("M", (0.3, 0.5, 0.8)), ("S", (1.1, 1.4))):
            for lam in cells:
                for o in range(40):
                    l = lam * (1 + 0.1 * rng.uniform(-1, 1))
                    for n in LENGTHS:
                        for z in (0.0, 0.01, 0.03, 0.1):
                            for m in METHODS:
                                r = row(s, m, lam, o, n, z, l, l)
                                rows.append(row(s, m, lam, o, n, z, l, l * (1.05 if works(m, r) else 1.8)))
        return rows

    true = world(lambda m, r: range_steps(r) > 4)
    fit = select(true)
    assert h3(true, fit["limits"])["verdict"] == "SUPPORTED" and h1(true)["verdict"] == "SUPPORTED"
    both = [{**r, "setting": k, "e": r["e"] if k == 1 else 0.0} for r in true for k in ((1, 25) if r["method"] in ("rosenstein", "kantz") else (1,))]
    assert select(both) == fit and [select(both, whole=True)["settings"][m]["512"] for m in METHODS] == [1, 25, 25, 1]
    # Only the exponent counts: A has no advantage over it.
    other = world(lambda m, r: r["lambda_T"] < 0.65)
    assert h3(other, select(other)["limits"])["verdict"] == "FALSIFIED" and h1(other)["verdict"] == "FALSIFIED"
    assert h2(world(lambda m, r: m == "kantz"))["verdict"] == "SUPPORTED" and h2(true)["verdict"] == "FALSIFIED"

    # Half of the orbits right: neither rule can be decided. A sticky series is not used.
    half = world(lambda m, r: r["orbit"] % 2 == 0)
    assert h1(half)["verdict"] == "INCONCLUSIVE"
    assert h2(world(lambda m, r: m == "kantz" or r["orbit"] % 2 == 0))["verdict"] == "INCONCLUSIVE"
    assert h3(world(lambda m, r: True), fit["limits"])["verdict"] == "INCONCLUSIVE"
    assert len(clean_rows([*true, {**true[0], "sticky": 1}, {**true[0], "set": "M-sticky"}])) == len(true)
    assert left_out([{**true[0], "sticky": 1}]) == [{"set": "M", "cell": 0.3, "N": 512, "series": 1}]
    assert len(errors_table(true)) == 5 * 4 * 3 * 4 and len(fit["T6"]) == 5 * 4 * 3 * 4 and constant_answer(true, 0.5)["by coupling"]["0.5"] < 0.1

    def labels(estimate):   # set -> estimate; surrogates of every series lie in 1.0 to 1.4
        return [row(s, m, 1.0, o, 8192, 0.03, 1.0, estimate[s], np.linspace(1.0, 1.4, 39)) for s in estimate for m in METHODS for o in range(120)]

    low = {m: {"8192": 0.1} for m in METHODS}
    good = {"M": 0.5, "R": 0.0, "N1": 1.2, "N2": 1.2, "N3": 1.2, "M-shuffled": 1.2}
    a, b = h4(labels(good), low); assert a["verdict"] == "SUPPORTED" and b["verdict"] == "SUPPORTED"
    assert [x["both"] for x in b["T5"] if x["set"] == "M"] == [1.0] * 4 and b["methods"]["wolf"]["size on M in random order"][0] == 0
    a, b = h4(labels({**good, "N1": 0.05}), low); assert a["verdict"] == "FALSIFIED"
    x = labels(good); x[0] = {**x[0], "spectrum_errors": [0.2] * 39 * 2}; assert x[0]["set"] == "M" and h4(x, low)[1]["verdict"] == "INCONCLUSIVE"   # 1.6 percent of M
    silent = [{**r, "surrogates": [float("nan")] * 39} if r["set"] == "N1" else r for r in labels(good)]
    assert h4(silent, low)[1]["methods"]["wolf"]["size on N1"] == "not measured"
    a, b = h4(labels({**good, "N3": 0.5}), low); assert b["verdict"] == "FALSIFIED"
    a, b = h4(labels({**good, "N1": 0.5}), low); assert b["verdict"] == "INCONCLUSIVE"        # the test itself is not valid
    a, b = h4(labels({**good, "R": 0.5}), low); assert a["verdict"] == "INCONCLUSIVE"         # the limit does not keep regular orbits out
    a, b = h4(labels({**good, "M": float("nan")}), low); assert b["verdict"] == "FALSIFIED"

    # Labels of R5 beside those of the run: every estimator once, with the settings of R5.
    one, r5 = ({m: {"8192": 25 if whole and m in ("rosenstein", "kantz") else 1} for m in METHODS} for whole in (False, True))
    x = labels(good); y = [{**r, "setting": 25} for r in x if r["method"] in ("rosenstein", "kantz")]
    assert with_settings(x + y, one) == x and Counter((r["method"], r["setting"]) for r in with_settings(x + y, r5)) == {(m, r5[m]["8192"]): 720 for m in METHODS}
    try:
        with_settings(y, r5)
        raise AssertionError("labels without Wolf and Eckmann-Ruelle were accepted")
    except SystemExit:
        pass
    # A sticky series is not in T5; a series that comes twice is refused; so are missing or mixed parts of the robustness.
    assert h4([{**x[0], "sticky": 1}, *x[1:]], low)[1]["T5"][0]["series"] == 119

    def refused(f, *args):
        try:
            f(*args)
        except SystemExit:
            return True
        return False

    assert refused(with_settings, x + x, one) and refused(one_study, [{"mode": "run"}, {"mode": "dry-robustness"}])
    with tempfile.TemporaryDirectory() as d:
        files = [Path(d) / f"{k}.json" for k in PARTS]
        for f, k in zip(files, PARTS):
            v = {"H1": "FALSIFIED", "H2": "FALSIFIED", "H3": "FALSIFIED", **({"H4a": "FALSIFIED", "H4b": "SUPPORTED" if k == "accuracy" else "FALSIFIED"} if k in ("accuracy", "whole-range") else {})}
            f.write_text(json.dumps({"part": k, "source": [{"mode": "run" if k == "accuracy" else "robustness"}], **{h: {"verdict": q} for h, q in v.items()}}), encoding="utf-8")
        assert [q["robust"] for q in robust(files).values()] == [True, True, True, True, False]
        assert refused(robust, files[:-1]) and refused(robust, [*files, files[0]])
    print("analysis self-test: PASS")


def main(argv):
    out = None
    if "--out" in argv:
        i = argv.index("--out"); out = argv[i + 1]; argv = argv[:i] + argv[i + 2:]
    if argv[1] == "selftest":
        return selftest()
    if argv[1] == "select":
        manifest(argv[2])
        rows = read(argv[2])
        fit = {"all": select(rows)}
        fit["whole-range"] = select(rows, whole=True)
        for c in sorted({r["cell"] for r in rows}):
            fit[f"without-{c:g}"] = select([r for r in rows if r["cell"] != c])
        if len(argv) > 4:
            manifest(argv[4])
            regular = read(argv[4])
            for k in ("all", "whole-range"):
                fit[k]["lambda_min"] = lambda_min(with_settings(regular, fit[k]["settings"]))
        with open(argv[3], "w", encoding="utf-8", newline="\n") as f:
            json.dump(fit, f, indent=1)
        print(json.dumps({k: v for k, v in fit["all"].items() if k != "T6"}, indent=1))
        return None
    if argv[1] == "robust":
        result = robust(argv[2:])
    else:
        part = next((k for k in PARTS if argv[3].endswith(f"-{k}.tsv")), None)
        if part is None:
            sys.exit(f"{argv[3]} is no table of the run or of its robustness")
        name = part if part in REFITTED else "all"
        source = [manifest(p, argv[2]) for p in argv[3:]]
        one_study(source)
        fit = json.loads(Path(argv[2]).read_text(encoding="utf-8"))
        everything = read(argv[3])
        rows = clean_rows(everything)
        result = {"part": part, "settings": name, "source": source, "H1": h1(rows), "H2": h2(rows), "H3": h3(rows, fit[name]["limits"]), "constant answer": constant_answer(rows, fit[name]["constant"])}
        if len(argv) > 4:
            labels = with_settings([r for p in argv[4:] for r in read(p)], fit[name]["settings"])
            result["H4a"], result["H4b"] = h4(labels, fit[name]["lambda_min"])
            result["T5"] = h4(labels, fit[name]["lambda_min"], 2048)[1]["T5"] + result["H4b"].pop("T5")
        result |= {"T2": errors_table(rows), "T3": {str(z): h2(rows, z) for z in sorted({r["noise"] for r in rows})},
                   "T7": {"left out": left_out(everything), "sticky orbits": errors_table([r for r in everything if r["set"].endswith("sticky")])}}
    text = json.dumps(result, indent=1)
    if out:
        with open(out, "w", encoding="utf-8", newline="\n") as f:
            f.write(text + "\n")
    print(json.dumps({k: v for k, v in result.items() if k[0] != "T"}, indent=1))
    return None


if __name__ == "__main__":
    main(sys.argv)
