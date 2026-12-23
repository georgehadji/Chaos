"""Oracle O33: second implementation of analysis Amendment D136 (E92 to E100).
python analysis-d136-oracle.py <export dir> <parameters.toml> <preregistration.md> <out json>
"""
import hashlib, itertools, json, math, os, re, sys, tomllib
from fractions import Fraction
import numpy as np
from scipy.stats import beta

B, BATCHES = 10000, 10
EPS = 2.0 ** -52
SUP, FAL, INC, NOD = "SUPPORTED", "FALSIFIED", "INCONCLUSIVE", "NOT_DECIDABLE"
OUT = {}


def put(key, value):
    if isinstance(value, np.ndarray):
        value = value.item()
    if isinstance(value, (np.floating, float)):
        v = float(value)
        value = v if math.isfinite(v) else "NaN" if math.isnan(v) else ("Infinity" if v > 0 else "-Infinity")
    elif isinstance(value, np.integer):
        value = int(value)
    elif isinstance(value, np.bool_):
        value = bool(value)
    elif value is None:
        value = "undefined"
    # N groups are descriptive: points and counts only
    if len(key) > 2 and str(key[2]).startswith("N=") and key[-1] in ("lo", "hi", "se_lo", "se_hi", "undefined_replicates", "verdict"):
        return
    name = "|".join(str(k) for k in key)
    assert name not in OUT, name
    OUT[name] = value


# ---------- rules ----------
def single(lo, hi, t):
    return SUP if lo >= t else FAL if hi < t else INC


def two(s, lo, hi, t):
    return SUP if s >= t[0] and lo >= t[1] else FAL if hi < t[1] else INC


def upper(lo, hi, t):
    return SUP if hi <= t else FAL if lo > t else INC


def band(lo, hi, a, b):
    return SUP if a <= lo and hi <= b else FAL if hi < a or lo > b else INC


def combine(verdicts, min_fam):
    d = [v for v in verdicts if v != NOD]
    if len(d) < min_fam:
        return INC
    return FAL if FAL in d else SUP if all(v == SUP for v in d) else INC


def hypothesis(subs):
    return FAL if FAL in subs else SUP if all(v == SUP for v in subs) else INC


def exact(x, m, a):
    lo = 0.0 if x == 0 else float(beta.ppf(a / 2, x, m - x + 1))
    hi = 1.0 if x == m else float(beta.ppf(1 - a / 2, x + 1, m - x))
    return lo, hi


def slope(x, y):
    x = np.asarray(x, float)
    y = np.asarray(y, float)
    dx = x - x.mean()
    return (y * dx).sum(axis=-1) / (dx * dx).sum()


def ratio(a, b):
    with np.errstate(divide="ignore", invalid="ignore"):
        r = np.asarray(a, float) / np.asarray(b, float)
    return np.where(np.asarray(b) == 0, np.nan, r)


class Boot:
    def __init__(self, seed, undefined_max):
        self.seed, self.umax = seed, undefined_max

    def draws(self, label, m):
        h = int.from_bytes(hashlib.sha256(label.encode()).digest()[:8], "little")
        return np.random.default_rng([self.seed, h]).integers(0, m, size=(B, m))

    def __call__(self, key, labels, sets, stat, level_alpha):
        """stat(list of arrays, replicates first) -> (replicates,) array; NaN means undefined.
        Puts point, lo, hi, se_lo, se_hi, undefined; returns (point, lo, hi, ok)."""
        point = float(stat([s[None] for s in sets])[0])
        res = [s[self.draws(l, len(s))] for l, s in zip(labels, sets)]
        v = np.concatenate([np.asarray(stat([r[i:i + 1000] for r in res]), float) for i in range(0, B, 1000)])
        good = ~np.isnan(v)
        nbad = int(B - good.sum())
        put(key + ("point",), point)
        put(key + ("undefined_replicates",), nbad)
        if nbad > self.umax * B or not good.any():
            for q in ("lo", "hi", "se_lo", "se_hi"):
                put(key + (q,), None)
            return point, None, None, False
        q = [level_alpha / 2, 1 - level_alpha / 2]
        lo, hi = np.quantile(v[good], q)
        batches = []
        for part in np.array_split(v, BATCHES):
            part = part[~np.isnan(part)]
            if part.size:
                batches.append(np.quantile(part, q))
        se = np.std(batches, axis=0, ddof=1) / math.sqrt(len(batches))
        put(key + ("lo",), lo)
        put(key + ("hi",), hi)
        put(key + ("se_lo",), se[0])
        put(key + ("se_hi",), se[1])
        return point, float(lo), float(hi), True


# ---------- reading ----------
class Item:
    def __init__(self, chunk, orbit, data):
        self.c, self.o, self.ok = chunk, orbit, chunk["status"] == "ok"
        self.h = float(Fraction(chunk.get("step_time", "1")))
        self.data = data
        self._t = None

    def arr(self, name):
        d = self.o["arrays"][name]
        n = int(np.prod(d["shape"]))
        a = np.frombuffer(self.data, dtype="<i8" if d["int"] else "<f8", count=n, offset=d["offset"])
        return a.reshape(d["shape"], order="F")

    @property
    def t(self):
        if self._t is None:
            self._t = self.arr("t")
        return self._t

    def row(self, n):
        i = int(np.searchsorted(self.t, n))
        return i if i < len(self.t) and self.t[i] == n else None

    def first_not_before(self, b):
        i = int(np.searchsorted(self.t, b))
        return i if i < len(self.t) else None

    def lyap(self):
        return self.arr("lyap/" + self.c["method"])

    def column(self, col):
        for name, d in self.o["arrays"].items():
            if name.startswith("series/") and col in d.get("columns", []):
                return self.arr(name)[:, d["columns"].index(col)]
        raise KeyError(col)

    def cqr(self):
        name = "series/" + self.c["method"]
        a = self.arr(name)
        return a[:, :-1], a[:, -1]


def nearest(t, x):
    """Index of the recorded step nearest x, a tie going to the larger step."""
    d = np.abs(t - x)
    return int(np.flatnonzero(d == d.min())[-1])


def main(exp, params_path, prereg_path, out_path):
    with open(os.path.join(exp, "index.toml"), "rb") as f:
        chunks = tomllib.load(f)["chunk"]
    with open(os.path.join(exp, "panel.toml"), "rb") as f:
        panel = tomllib.load(f)
    with open(os.path.join(exp, "data.bin"), "rb") as f:
        data = f.read()
    with open(params_path, "rb") as f:
        P = {k: v["value"] for k, v in tomllib.load(f).items()}
    text = open(prereg_path, encoding="utf-8").read()
    bound = re.findall(r"^\s*(?:run\.health\.)?control_bound\s*=\s*([0-9.eE+-]+)", text, re.M)
    assert len(bound) == 1, "control_bound not unique in preregistration"
    bound = float(bound[0])

    items = {}   # (arm base, method, integrator) -> {orbit id: Item}
    for c in chunks:
        if c["precision"] != "Float64":
            continue
        for arm in c["arms"]:
            base = re.sub(r"_(m|f|d\d+|f3)$", "", arm)
            for o in c["orbit"]:
                slot = items.setdefault((base, c["method"], c.get("integrator", "")), {})
                assert o["id"] not in slot, ("two items with one identity", base, c["method"], o["id"])
                slot[o["id"]] = Item(c, o, data)

    def find(base, method, integ=None):
        """Items of one arm and method with status ok, any integrator unless given."""
        d = {}
        for (b, m, i), v in items.items():
            if b == base and m == method and (integ is None or i == integ):
                for k, it in v.items():
                    if it.ok:
                        assert k not in d, ("ambiguous item", base, method, k)
                        d[k] = it
        if not d:  # a wrong arm name must not pass silently
            print("warning: no ok item for", base, method, integ)
        return d

    orbits = {o["id"]: o for o in panel["orbit"]}
    cellinfo = panel["manifest"]["cell"]
    cells = sorted({c["cell"].split(":")[0] for c in chunks} - {"controls"})
    study = sorted(i for i, o in orbits.items() if not o["control"] and o["cell"] in cells)
    fam_of = lambda cell: {"y3": "Y3", "y4": "Y4", "f3": "F3"}[cell.split("-")[0]]
    ndof = lambda cell: int(re.match(r"y4-n(\d+)", cell)[1]) if cell.startswith("y4") else 2
    FAMS = ["Y3", "Y4", "F3"]
    GROUPS = FAMS + cells
    NG = [f"N={n}" for n in sorted({ndof(c) for c in cells})]
    ALLG = GROUPS + NG
    in_group = lambda i, g: (ndof(orbits[i]["cell"]) == int(g[2:]) if g.startswith("N=")
                             else fam_of(orbits[i]["cell"]) == g or orbits[i]["cell"] == g)
    m_h = {1: P["m_h"][0], 2: P["m_h"][1], 3: P["m_h"][2]}
    alpha = {k: 0.05 / v for k, v in m_h.items()}
    for k, v in m_h.items():
        put(("meta", "", "", "", f"H{k}", "m"), v)
    boot = Boot(P["bootstrap_seed"], P["undefined_max"])
    label = lambda item, grp, oset, var: f"p3hd2|{item}|{grp}|{oset}|{var}"
    min_set, min_fam = P["min_set"], P["min_families"]
    N1 = P["N_1"]

    # ---------- gate ----------
    worst = 0.0
    for (base, meth, integ), v in sorted(items.items()):
        if base != "controls":
            continue
        for i, it in sorted(v.items()):
            assert it.ok, "control chunk failed"
            lam = it.lyap()[it.row(N1)]
            err = float(np.max(np.abs(lam - np.array(orbits[i]["exact_exponents"][:len(lam)]))))
            put(("gate", i, "controls", meth, "", "max_error"), err)
            worst = max(worst, err)
    put(("gate", "", "", "", "", "bound"), bound)
    put(("gate", "", "", "", "", "pass"), worst <= bound)
    if worst > bound:
        json.dump(OUT, open(out_path, "w"), indent=1)
        print("control gate failed: defect only")
        return

    # ---------- labels (E92) ----------
    l5 = find("est1", "L5")
    lab = {}
    for i in study:
        it = l5.get(i)
        if it is None:
            continue
        lam = it.lyap()[:, 0]
        r1, rs = it.row(N1), it.row(P["t_scr"])
        rp = nearest(it.t, N1 / 10)
        T = N1 * it.h
        g1, gp = T * lam[r1], it.t[rp] * it.h * lam[rp]
        phi = max(P["phi_min"], P["phi_factor"] * math.log(T) / T)
        ref = float(lam[r1])
        r = g1 / gp if gp > 0 else math.nan
        if gp > 0 and r <= P["regular_ratio"] and ref < phi:
            rho = "R"
        elif gp > 0 and r >= P["chaotic_ratio"] and ref >= phi:
            rho = "C"
        else:
            rho = "U"
        sets, part = rho, ""
        if rho == "C":
            c1 = lam[rs] / ref <= P["weak_growth"]
            c2 = ref <= P["weak_quantile_fraction"] * float(cellinfo[orbits[i]["cell"]]["Lambda_q"])
            sets = "W" if c1 or c2 else "S"
            part = "W1" if c1 else "W2" if c2 else ""
        lab[i] = dict(rho=rho, set=sets, part=part, ref=ref, lam_ref=it.lyap()[r1], r=r)
        for k, v in (("rho", rho), ("set", sets), ("part", part), ("r", r), ("lambda_ref", ref), ("phi", phi)):
            put(("label", i, orbits[i]["cell"], "", "", k), v)

    def members(group, sets):
        return [i for i in sorted(lab) if in_group(i, group) and lab[i]["set"] in sets.split("+")]

    # T1
    for g in GROUPS:
        allg = [i for i in study if in_group(i, g)]
        for s in "RWSU":
            put(("T1", s, g, "", "", "count"), len(members(g, s)))
        for s in ("W1", "W2"):
            put(("T1", s, g, "", "", "count"), sum(lab[i]["part"] == s for i in lab if in_group(i, g)))
        put(("T1", "excluded", g, "", "", "count"), sum(i not in lab for i in allg))
        put(("T1", "all", g, "", "", "count"), len(allg))
        for dc in sorted({orbits[i]["class"] for i in allg}):
            put(("T1", "design_" + dc, g, "", "", "count"), sum(orbits[i]["class"] == dc for i in allg))
            for s in "RWSU":
                put(("T1", "design_" + dc, g, "", "rho_set_" + s, "confusion"),
                    sum(orbits[i]["class"] == dc for i in members(g, s)))
    for c in cells:
        put(("T1", "", c, "", "", "Lambda_q"), float(cellinfo[c]["Lambda_q"]))

    def column(vals, ids):
        return np.array([vals[i] for i in ids], float)

    def fraction(key, x, m, a):
        put(key + ("x",), int(x))
        put(key + ("m",), int(m))
        if m == 0:
            for q in ("point", "lo", "hi"):
                put(key + (q,), None)
            return None
        lo, hi = exact(int(x), int(m), a)
        for q, v in (("point", x / m), ("lo", lo), ("hi", hi)):
            put(key + (q,), v)
        return x / m, lo, hi

    # ---------- H1 ----------
    qr = {m: find("est1", m) for m in ("L1", "L3", "L4", "L4b", "L5")}
    dqr, db = {}, {}
    for i in lab:
        if lab[i]["rho"] == "U":
            continue
        end = lambda m: qr[m][i].lyap()[qr[m][i].row(N1)]
        if all(i in qr[m] for m in ("L3", "L4", "L4b", "L5")):
            a = np.stack([end(m) for m in ("L3", "L4", "L4b", "L5")])
            dqr[i] = float(np.max(a.max(0) - a.min(0)))
        if i in qr["L1"]:
            db[i] = float(abs(end("L1")[0] - end("L5")[0]))
    verdicts = {}
    for hyp, vals in (("H1a", dqr), ("H1b", db)):
        fam = []
        for g in ALLG:
            ids = [i for i in members(g, "R+W+S") if i in vals]
            key = (hyp, "R+W+S", g, "", "")
            res = fraction(key, sum(vals[i] <= P["delta_qr_max"] for i in ids), len(ids), alpha[1])
            if ids:
                wi = max(ids, key=lambda i: vals[i])
                put(("T3", "R+W+S", g, hyp, "worst", "orbit"), wi)
                put(("T3", "R+W+S", g, hyp, "worst", "value"), vals[wi])
            if g in FAMS:
                v = single(res[1], res[2], P["f_min"]) if len(ids) >= min_set else NOD
                put(key + ("verdict",), v)
                fam.append(v)
        for i, v in vals.items():
            put(("T3", i, "orbit", hyp, "", "value"), v)
        verdicts[hyp] = combine(fam, min_fam)
        put((hyp, "", "all", "", "", "verdict"), verdicts[hyp])

    # H1c and H2a: spread over est2
    MEM = [("L1", "est2_l1"), ("L3", "est2_l3"), ("L4", "est2_l4"), ("L4b", "est2_l4b"), ("L5", "est2_l5")]
    est2 = [(m, find(arm, m)) for m, arm in MEM]
    spread, nagr, nconv, reached = {}, {}, {}, {}
    for i in lab:
        if not all(i in v for _, v in est2):
            continue
        its = [v[i] for _, v in est2]
        t = its[0].t
        assert all(np.array_equal(t, x.t) for x in its)
        full = np.stack([x.lyap() for x in its[1:]])
        hi, lo = full.max(0), full.min(0)
        l1 = its[0].lyap()[:, 0]
        hi, lo = hi.copy(), lo.copy()
        hi[:, 0] = np.maximum(hi[:, 0], l1)
        lo[:, 0] = np.minimum(lo[:, 0], l1)
        sig = np.max(hi - lo, axis=1)
        upto = t <= N1
        t, sig, l1, full = t[upto], sig[upto], l1[upto], full[:, upto]
        ref, vec = lab[i]["ref"], lab[i]["lam_ref"]

        def first_stay(ok):
            bad = np.flatnonzero(~ok)
            if not len(bad):
                return int(t[0]), True
            if bad[-1] == len(t) - 1:
                return N1, False
            return int(t[bad[-1] + 1]), True

        spread[i] = (t, sig)
        nagr[i], reached[i] = first_stay(sig <= P["agree_tol"] * ref)
        tol = P["conv_tol"] * np.maximum(np.abs(vec), P["conv_floor"] * ref)
        ok = np.all(np.abs(full - vec) <= tol, axis=(0, 2)) & (np.abs(l1 - vec[0]) <= tol[0])
        nconv[i] = first_stay(ok)[0]
        if lab[i]["rho"] != "U":
            put(("T4", i, "orbit", "", "", "n_agr"), nagr[i])
            put(("T4", i, "orbit", "", "", "n_agr_reached"), reached[i])
            put(("T4", i, "orbit", "", "", "n_conv"), nconv[i])

    def med_ratio(a):
        return ratio(np.median(a[0], axis=1), np.median(a[1], axis=1))

    fam = []
    for g in ALLG:
        for wname in ("W", "W1", "W2"):
            W = [i for i in members(g, "W") if i in nagr and (wname == "W" or lab[i]["part"] == wname)]
            S = [i for i in members(g, "S") if i in nagr]
            key = ("H1c", wname + "/S", g, "", "Q_agr")
            put(key + ("m_W",), len(W))
            put(key + ("m_S",), len(S))
            res = None
            if W and S:
                res = boot(key, [label("H1c", g, wname, "agr"), label("H1c", g, "S", "agr")],
                           [column(nagr, W), column(nagr, S)], med_ratio, alpha[1])
                for n, ids in ((wname, W), ("S", S)):
                    put(("T4", n, g, "", "n_agr_" + wname, "median"), np.median(column(nagr, ids)))
                    put(("T4", n, g, "", "n_conv_" + wname, "median"), np.median(column(nconv, ids)))
                    put(("T4", n, g, "", "n_agr_" + wname, "never"), sum(not reached[i] for i in ids))
                boot(("H1c", wname + "/S", g, "", "Q_conv"), [label("H1c", g, wname, "conv"), label("H1c", g, "S", "conv")],
                     [column(nconv, W), column(nconv, S)], med_ratio, alpha[1])
                put(("T4", wname + "/S", g, "", "n_conv", "Q_conv"),
                    ratio(np.median(column(nconv, W)), np.median(column(nconv, S))))
            if g in FAMS and wname == "W":
                v = two(res[0], res[1], res[2], P["q_agr"]) if len(W) >= min_set and len(S) >= min_set and res[3] else NOD
                put(("H1c", "", g, "", "", "verdict"), v)
                fam.append(v)
    verdicts["H1c"] = combine(fam, min_fam)
    put(("H1c", "", "all", "", "", "verdict"), verdicts["H1c"])
    put(("H1", "", "all", "", "", "verdict"), hypothesis([verdicts[h] for h in ("H1a", "H1b", "H1c")]))

    # ---------- H2a ----------
    Rn = {}
    for i, (t, sig) in spread.items():
        k = np.flatnonzero(t == P["n_h2"])
        assert len(k), "n_h2 not recorded"
        Rn[i] = (float(sig[k[0]] / lab[i]["ref"]) if lab[i]["ref"] != 0 else math.nan, float(sig[k[0]]))
        put(("T6", i, "orbit", "", "", "sigma"), Rn[i][1])
    R = {i: v[0] for i, v in Rn.items()}
    famM, famQ = [], []
    for g in ALLG:
        W = [i for i in members(g, "W") if i in R]
        S = [i for i in members(g, "S") if i in R]
        Reg = [i for i in members(g, "R") if i in R]
        put(("T6", "R", g, "", "sigma", "median"), np.median([Rn[i][1] for i in Reg]) if Reg else None)
        put(("H2a", "R", g, "", "sigma_median", "point"), np.median([Rn[i][1] for i in Reg]) if Reg else None)
        for wn in ("W1", "W2"):
            ids = [i for i in W if lab[i]["part"] == wn]
            put(("H2a", wn, g, "", "M_W", "m_W"), len(ids))
            if ids:
                boot(("H2a", wn, g, "", "M_W"), [label("H2a", g, wn, "M")], [column(R, ids)],
                     lambda a: np.median(a[0], axis=1), alpha[2])
            if ids and S:
                boot(("H2a", wn + "/S", g, "", "M_W/M_S"), [label("H2a", g, wn, "ratio"), label("H2a", g, "S", "ratio")],
                     [column(R, ids), column(R, S)], med_ratio, alpha[2])
        kM, kQ = ("H2a", "W", g, "", "M_W"), ("H2a", "W/S", g, "", "M_W/M_S")
        put(kM + ("m_W",), len(W))
        put(kQ + ("m_W",), len(W))
        put(kQ + ("m_S",), len(S))
        rM = boot(kM, [label("H2a", g, "W", "M")], [column(R, W)], lambda a: np.median(a[0], axis=1), alpha[2]) if W else None
        rQ = boot(kQ, [label("H2a", g, "W", "ratio"), label("H2a", g, "S", "ratio")],
                  [column(R, W), column(R, S)], med_ratio, alpha[2]) if W and S else None
        if S:
            put(("T6", "S", g, "", "R", "median"), np.median(column(R, S)))
        for wn in ("W1", "W2"):
            ids = [i for i in W if lab[i]["part"] == wn]
            put(("T6", wn, g, "", "R", "median"), np.median(column(R, ids)) if ids else None)
            put(("T6", wn + "/S", g, "", "R", "ratio"), ratio(np.median(column(R, ids)), np.median(column(R, S))) if ids and S else None)
        if g in FAMS:
            v = two(rM[0], rM[1], rM[2], P["m_w"]) if len(W) >= min_set and rM[3] else NOD
            put(kM + ("verdict",), v)
            famM.append(v)
            v = two(rQ[0], rQ[1], rQ[2], P["m_ratio"]) if len(W) >= min_set and len(S) >= min_set and rQ[3] else NOD
            put(kQ + ("verdict",), v)
            famQ.append(v)
    verdicts["H2a_M"], verdicts["H2a_ratio"] = combine(famM, min_fam), combine(famQ, min_fam)
    put(("H2a", "", "all", "", "M_W", "verdict"), verdicts["H2a_M"])
    put(("H2a", "", "all", "", "M_W/M_S", "verdict"), verdicts["H2a_ratio"])

    # ---------- H2b ----------
    def at_time(it, T, series=None):
        """Row of the item at time T, None if not recorded."""
        n = T / it.h
        assert abs(n - round(n)) < 1e-9, ("time is not a step", T, it.h)
        return it.row(int(round(n)))

    def lam1_at(it, T):
        r = at_time(it, T)
        assert r is not None, ("time not recorded", T, it.c["file"])
        return float((it.cqr()[0] if it.c.get("kind") == "cqr" else it.lyap())[r, 0])

    T = P["T_f_integrator"]
    hint = {}
    for (base, meth, integ), v in items.items():
        if base.startswith("hint") and meth == "L5":
            hint[integ] = {i: lam1_at(it, T) for i, it in v.items() if it.ok}
    REF, EFF, NUL = "KahanLi,8,1/40", P["effect_arm"], P["null_arm"]
    estm = {e: find("est1", e) for e in ("L1", "L3", "L4", "L4b")}
    estm.update({c: find("cqr", c) for c in ("cqr2", "cqr4")})
    est5 = {i: lam1_at(it, T) for i, it in qr["L5"].items() if fam_of(orbits[i]["cell"]) == "F3"}
    diff = {e: {i: lam1_at(it, T) - est5[i] for i, it in v.items() if i in est5} for e, v in estm.items()}
    ENAMES = ["L1", "L3", "L4", "L4b", "cqr4"]
    subs = []
    for oset in ("W", "S"):
        base = [i for i in members("F3", oset) if i in hint[REF] and i in hint[EFF] and i in hint[NUL]
                and all(i in diff[e] for e in ENAMES)]
        put(("H2b", oset, "F3", "", "", "m_orbits"), len(base))
        if not base:
            put(("H2b", oset, "F3", "", "", "verdict"), NOD)
            subs.append(NOD)
            continue
        lab_b = [label("H2b", "F3", oset, "d")]
        cols = [column(hint[EFF], base) - column(hint[REF], base), column(hint[NUL], base) - column(hint[REF], base)]
        E = np.stack([column(diff[e], base) for e in ENAMES], axis=1)
        M = np.column_stack(cols + [E])
        d = boot(("H2b", oset, "F3", EFF, "d"), lab_b, [M], lambda a: a[0][:, :, 0].mean(1), alpha[2])
        d0 = boot(("H2b", oset, "F3", NUL, "d0"), lab_b, [M], lambda a: a[0][:, :, 1].mean(1), alpha[2])
        e = boot(("H2b", oset, "F3", "", "E_eff"), lab_b, [M], lambda a: np.abs(a[0][:, :, 2:].mean(1)).max(1), alpha[2])
        mref = float(column(hint[REF], base).mean())
        put(("H2b", oset, "F3", REF, "m_a", "value"), mref)
        if len(base) < min_set:
            v = NOD
        elif d0[1] > 0 or d0[2] < 0:
            v = INC
        elif (d[1] > 0 or d[2] < 0) and min(abs(d[1]), abs(d[2])) >= P["effect_factor"] * e[2]:
            v = SUP
        elif d[1] <= 0 <= d[2] and max(abs(d[1]), abs(d[2])) <= P["null_band"] * mref:
            v = FAL
        else:
            v = INC
        put(("H2b", oset, "F3", "", "", "verdict"), v)
        subs.append(v)

        dall = {}
        for a in sorted(hint):
            ids = [i for i in members("F3", oset) if i in hint[a] and i in hint[REF]]
            if not ids:
                continue
            put(("T7", oset, "F3", a, "m_a", "value"), column(hint[a], ids).mean())
            put(("T7", oset, "F3", a, "m_a", "count"), len(ids))
            if a != REF:
                diffa = column(hint[a], ids) - column(hint[REF], ids)
                dall[a] = float(diffa.mean())
                boot(("T7", oset, "F3", a, "d"), [label("H2b", "F3", oset, a)], [diffa], lambda x: x[0].mean(1), alpha[2])
        for en, ev in diff.items():
            ids = [i for i in base if i in ev]
            put(("T7", oset, "F3", en, "E", "signed_mean_diff"), column(ev, ids).mean())
        ids = [i for i in base if i in diff["cqr2"]]
        if ids:
            boot(("T7", oset, "F3", "cqr2", "abs_E"), [label("H2b", "F3", oset, "cqr2")], [column(diff["cqr2"], ids)],
                 lambda x: np.abs(x[0].mean(1)), alpha[2])
        for src, dst in [((a, "d"), (a, "d")) for a in dall if a != EFF] + [(("cqr2", "abs_E"), ("cqr2", "E_eff"))] \
                + [((mt, "slope"), (mt, "slope")) for mt in ("Leapfrog", "PEFRL", "KahanLi")]:
            pre = "|".join(("T7", oset, "F3") + src) + "|"
            for k in [k for k in OUT if k.startswith(pre)]:
                put(("H2b", oset, "F3") + dst + (k[len(pre):],), OUT[k])
        ie = max(abs(v) for v in dall.values())
        ee = max(abs(column(diff[x], base).mean()) for x in ENAMES)
        put(("T7", oset, "F3", "", "I_eff", "value"), ie)
        put(("T7", oset, "F3", "", "Q_IE", "value"), ratio(ie, ee))
        put(("T7", oset, "F3", "discrete", "Q_IE", "value"),
            ratio(ie, max(abs(column(diff[x], base).mean()) for x in ENAMES[:-1])))
        # slope of ln|m_a - m_ref| on ln h; the reference itself has d = 0 and is left out
        for meth in ("Leapfrog", "PEFRL", "KahanLi"):
            arms = [a for a in sorted(hint) if a.split(",")[0] == meth and a != REF]
            ids = [i for i in members("F3", oset) if i in hint[REF] and all(i in hint[a] for a in arms)]
            if len(arms) < 2 or not ids:
                continue
            lh = [math.log(float(Fraction(a.split(",")[2]))) for a in arms]
            Md = np.stack([column(hint[a], ids) - column(hint[REF], ids) for a in arms], axis=1)

            def sl(x, lh=lh):
                with np.errstate(divide="ignore", invalid="ignore"):
                    y = np.log(np.abs(x[0].mean(1)))
                    y = np.where(np.isfinite(y), y, np.nan)
                    return slope(lh, y)
            boot(("T7", oset, "F3", meth, "slope"), [label("H2b", "F3", oset, "slope-" + meth)], [Md], sl, alpha[2])
            put(("T7", oset, "F3", meth, "slope", "steps_used"), len(arms))
    verdicts["H2b"] = combine(subs, 1)
    put(("H2b", "", "all", "", "", "verdict"), verdicts["H2b"])
    put(("H2", "", "all", "", "", "verdict"), hypothesis([verdicts[h] for h in ("H2a_M", "H2a_ratio", "H2b")]))

    # ---------- H2c ----------
    STEP = {"1/10": ("hcqr_10", "KahanLi,8,1/10"), "1/20": ("hcqr_20", "KahanLi,8,1/20"), "1/40": ("hcqr_40", "KahanLi,8,1/40")}
    pairs = {}  # (orbit source, q) -> (L5 items, CQR items)
    for s, (arm, integ) in STEP.items():
        base5 = find(arm, "L5", integ)
        q2 = find(arm, "cqr2_h10" if s == "1/10" else "cqr2", integ)
        pairs[("K" + s, 2)] = (base5, q2)
        pairs[("K" + s, 4)] = (base5, find(arm, "cqr4", integ))
    pairs[("P1/20", 4)] = (find("hcqr_pefrl_20", "L5", "PEFRL,,1/20"), find("hcqr_pefrl_20", "cqr4", "PEFRL,,1/20"))

    def bias(src, q, T):
        a, b = pairs[(src, q)]
        out = {}
        for i in a:
            if i not in b:
                continue
            ra, rb = at_time(a[i], T), at_time(b[i], T)
            assert ra is not None and rb is not None, ("T_c not recorded", src, q, T)
            out[i] = float(np.max(np.abs(b[i].cqr()[0][rb] - a[i].lyap()[ra])))
        return out

    lnh = [math.log(1 / 10), math.log(1 / 20), math.log(1 / 40)]

    def lslope(x):
        with np.errstate(divide="ignore", invalid="ignore"):
            y = np.log(np.median(x[0], axis=1))
            return slope(lnh, np.where(np.isfinite(y), y, np.nan))

    pooled = []
    for T, hyp in ((P["T_c"], "H2c"), (P["T_c_reported"], "T8")):
        b = {k: bias(k[0], k[1], T) for k in pairs}
        for k, v in b.items():
            for i, x in v.items():
                put(("T8", i, "orbit", f"q{k[1]}", f"{k[0]}@T={T}", "b"), x)
        for oset in ("R+W+S+U", "R", "W", "S", "U"):
            ids0 = members("F3", oset.replace("+", "+"))
            for q in (2, 4):
                ks = [(f"K{s}", q) for s in STEP]
                ids = [i for i in ids0 if all(i in b[k] for k in ks)]
                key = (hyp, oset, "F3", f"q{q}", f"slope@T={T}")
                put(key + ("m_orbits",), len(ids))
                if ids:
                    for k in ks:
                        put((hyp, oset, "F3", f"q{q}", f"{k[0]}@T={T}", "median_b"), np.median(column(b[k], ids)))
                    Mx = np.stack([column(b[k], ids) for k in ks], axis=1)
                    r = boot(key, [label("H2c", "F3", oset, f"slope{q}-{T}")], [Mx], lslope, alpha[2])
                if hyp == "H2c" and oset == "R+W+S+U":
                    if len(ids) >= min_set and r[3]:
                        v = single(r[1], r[2], q - P["slope_margin"])
                    else:
                        v = NOD
                    put(key + ("verdict",), v)
                    pooled.append(v)
            ks = [("P1/20", 4), ("K1/20", 4)]
            ids = [i for i in ids0 if all(i in b[k] for k in ks)]
            key = (hyp, oset, "F3", "q4", f"rho_int@T={T}")
            put(key + ("m_orbits",), len(ids))
            if ids:
                Mx = np.stack([column(b[k], ids) for k in ks], axis=1)
                put((hyp, oset, "F3", "q4", f"P1/20@T={T}", "median_b"), np.median(Mx[:, 0]))
                r = boot(key, [label("H2c", "F3", oset, f"rho-{T}")], [Mx],
                         lambda x: ratio(np.median(x[0][:, :, 0], axis=1), np.median(x[0][:, :, 1], axis=1)), alpha[2])
            if hyp == "H2c" and oset == "R+W+S+U":
                v = band(r[1], r[2], *P["rho_int_band"]) if len(ids) >= min_set and r[3] else NOD
                put(key + ("verdict",), v)
                pooled.append(v)
    put(("H2c", "", "all", "", "", "verdict"),
        NOD if all(v == NOD for v in pooled) else hypothesis([INC if v == NOD else v for v in pooled]))
    for (src, q), (_, c) in pairs.items():
        ids = [i for i in c if i in lab]
        if ids:
            put(("T8", "all", "F3", f"q{q}", src, "max_frame_defect"), max(float(np.max(c[i].cqr()[1])) for i in ids))
            put(("T8", "all", "F3", f"q{q}", src, "max_frame_defect_at_T_c"),
                max(float(c[i].cqr()[1][at_time(c[i], P["T_c"])]) for i in ids))

    # ---------- verdicts (E98) ----------
    def n_res(k):
        return math.inf if k == 2 else (P["floor_factor"] * 2 * k * EPS) ** (-1 / (2 * (k - 2)))

    def n_c(x):
        if not x.startswith("GALI_"):
            return P["N_c"]
        return max(b for b in P["budgets"] if b <= n_res(int(x[-1])))

    tg = {"m": find("ind2", "tg_m"), "f": find("ind2", "tg_f")}
    ga = {"m": find("ind4", "ga4_m"), "f": find("ind4", "ga4_f")}
    ind2 = {**tg["m"], **tg["f"]}
    ind4 = {**ga["m"], **ga["f"]}
    RATIO = {"FLI": "FLI.fli", "MEGNO": "MEGNO.Ybar20_1", "OFLI": "OFLI.ofli"}

    def series(i, x):
        """(item, verdict per recorded row): 1 chaotic, 0 regular, -1 undecided. None if no item."""
        if x in ("GALI_2", "FLI", "MEGNO", "OFLI"):
            it = ind2.get(i)
        elif x == "LE":
            it = qr["L5"].get(i)
        else:
            it = ind4.get(i)
        if it is None or (x == "OFLI" and fam_of(orbits[i]["cell"]) != "F3"):
            return None
        t = it.t
        if x.startswith("GALI") or x == "G2_ind4":
            k = 2 if x == "G2_ind4" else int(x[-1])
            g = it.column("SALI.sali" if x == "GALI_2" else f"GALI.gali{k}")
            thr = P["zeta"] * t.astype(float) ** (-2 * (k - 2))
            v = np.where(g <= thr, 1, 0)
            v[~np.isfinite(g) | ((g < 2 * k * EPS) & (t > n_res(k)))] = -1
            return it, v
        a = it.lyap()[:, 0] if x == "LE" else it.column(RATIO[x])
        prev = np.array([nearest(t, n / 10) for n in t])
        den = t[prev] * it.h * a[prev] if x == "LE" else a[prev]
        num = t * it.h * a if x == "LE" else a
        und = ~np.isfinite(num) | ~np.isfinite(den) | ~(den > 0)
        with np.errstate(divide="ignore", invalid="ignore"):
            r = num / den
            ch = r >= P["ratio_chaotic"]
            if x == "LE":
                T = t * it.h
                ch &= a >= np.maximum(P["phi_min"], P["phi_factor"] * np.log(T) / T)
        v = np.where(ch, 1, 0)
        v[und] = -1
        return it, v

    IX = {f: ["GALI_2", "GALI_3", "GALI_4", "MEGNO", "FLI"] + (["OFLI"] if f == "F3" else []) for f in FAMS}
    ix_of = lambda g: IX["Y4"] if g.startswith("N=") else IX[fam_of(g) if g in cells else g]
    ALL = ["GALI_2", "GALI_3", "GALI_4", "MEGNO", "FLI", "OFLI", "LE", "G2_ind4"]
    V = {(i, x): s for i in lab for x in ALL if (s := series(i, x)) is not None}
    for x in ("GALI_2", "GALI_3", "GALI_4", "MEGNO"):
        put(("meta", "", "", x, "", "N_c"), n_c(x))
    for k in (3, 4):
        put(("meta", "", "", f"GALI_{k}", "", "n_res"), n_res(k))

    def at_budget(i, x, b):
        if (i, x) not in V:
            return None
        it, v = V[(i, x)]
        r = it.first_not_before(b)
        return None if r is None else int(v[r])

    # T9
    agree_cache = {}
    for g in ALLG:
        for oset in ("R", "W", "S"):
            ids = members(g, oset)
            if not ids:
                continue
            for b in P["budgets"]:
                vb = {x: {i: at_budget(i, x, b) for i in ids} for x in ALL}
                for x in ALL:
                    have = [vb[x][i] for i in ids if vb[x][i] is not None]
                    if not have:
                        continue
                    for name, code in (("chaotic", 1), ("regular", 0), ("undecided", -1)):
                        put(("T9", oset, g, x, f"b={b}", "n_" + name), have.count(code))
                IS = ix_of(g)
                for x, y in itertools.combinations(IS, 2):
                    both = [(vb[x][i], vb[y][i]) for i in ids if vb[x][i] in (0, 1) and vb[y][i] in (0, 1)]
                    N = len(both)
                    cc, cr, rc, rr = (both.count(p) for p in ((1, 1), (1, 0), (0, 1), (0, 0)))
                    key = ("T9", oset, g, f"{x}~{y}", f"b={b}")
                    for q, v in (("cc", cc), ("cr", cr), ("rc", rc), ("rr", rr)):
                        put(key + (q,), v)
                    if N:
                        po = (cc + rr) / N
                        pe = ((cc + cr) * (cc + rc) + (rc + rr) * (cr + rr)) / N ** 2
                        put(key + ("A",), po)
                        put(key + ("kappa",), (po - pe) / (1 - pe) if pe < 1 else 0.0)
                    else:
                        put(key + ("A",), None)
                        put(key + ("kappa",), None)
                D = [i for i in ids if all(vb[x][i] in (0, 1) for x in IS)]
                put(("T9", oset, g, "I_X", f"b={b}", "m_D"), len(D))
                if D:
                    Mx = np.array([[vb[x][i] for x in IS] for i in D])
                    agree = np.stack([Mx[:, p] == Mx[:, q] for p, q in itertools.combinations(range(len(IS)), 2)], axis=1)
                    put(("T9", oset, g, "I_X", f"b={b}", "U"), np.mean(~agree.all(1)))
                    put(("T9", oset, g, "I_X", f"b={b}", "A_min"), agree.mean(0).min())
                    if b == P["b_primary"]:
                        agree_cache[(g, oset)] = (D, agree.astype(float))

    # undecided counts, M4 outcomes on the budget list, P149 disagreement
    def outcome(i, x):
        bs = [b for b in P["budgets"] if b <= n_c(x)]
        v = [at_budget(i, x, b) for b in bs]
        last = v[-1]
        k = len(v)
        while k and v[k - 1] == last and last in (0, 1):
            k -= 1
        if k == len(v) or bs[k] > n_c(x) / 4:
            return "undetected"
        return "correct" if last == (lab[i]["rho"] == "C") else "wrong"

    outc = {(i, x): outcome(i, x) for (i, x) in V if x != "G2_ind4" and lab[i]["rho"] != "U"}
    for g in ALLG:
        for oset in ("R", "W", "S", "W1", "W2"):
            ids = [i for i in members(g, "W" if oset.startswith("W") else oset)
                   if not oset[-1].isdigit() or lab[i]["part"] == oset]
            if oset != "R":
                D = agree_cache.get((g, "W" if oset.startswith("W") else oset), ([], None))[0]
                put(("H3a", oset, g, "", "", "n_undecided"), len(ids) - len(set(D) & set(ids)))
                put(("H3a", oset, g, "", "", "n_missing_item"),
                    sum(any((i, x) not in V for x in ix_of(g)) for i in ids))
            if oset in ("W1", "W2"):
                continue
            for x in ix_of(g) + (["OFLI"] if g.startswith("N=") else []) + ["LE"]:
                have = [outc[(i, x)] for i in ids if (i, x) in outc]
                if have:
                    for name in ("correct", "wrong", "undetected"):
                        put(("T9", oset, g, x, "M4", "n_" + name), have.count(name))
            for b in P["budgets"]:
                both = [(at_budget(i, "GALI_2", b), at_budget(i, "G2_ind4", b)) for i in ids]
                both = [(p, q) for p, q in both if p in (0, 1) and q in (0, 1)]
                if ids:
                    put(("T9", oset, g, "GALI_2~G2_ind4", f"b={b}", "m_decided"), len(both))
                    put(("T9", oset, g, "GALI_2~G2_ind4", f"b={b}", "n_disagree"), sum(p != q for p, q in both))

    # ---------- H3a ----------
    famU, famA = [], []
    for g in ALLG:
        for oset in ("W", "S", "W1", "W2"):
            base_set = "W" if oset.startswith("W") else "S"
            if (g, base_set) not in agree_cache:
                D, agree = [], None
            else:
                D, agree = agree_cache[(g, base_set)]
                if oset in ("W1", "W2"):
                    keep = [k for k, i in enumerate(D) if lab[i]["part"] == oset]
                    D, agree = [D[k] for k in keep], agree[keep]
            key = ("H3a", oset, g, "", "U")
            res = fraction(key, int((~(agree == 1).all(1)).sum()) if D else 0, len(D), alpha[3])
            kA = ("H3a", oset, g, "", "A_min")
            ra = boot(kA, [label("H3a", g, oset, "Amin")], [agree], lambda a: a[0].mean(1).min(1), alpha[3]) if D else None
            if g in FAMS and oset == "W":
                ok = len(D) >= min_set
                v = two(res[0], res[1], res[2], P["u"]) if ok else NOD
                put(key + ("verdict",), v)
                famU.append(v)
                v = upper(ra[1], ra[2], P["a_min_max"]) if ok and ra[3] else NOD
                put(kA + ("verdict",), v)
                famA.append(v)
    verdicts["H3a_U"], verdicts["H3a_A"] = combine(famU, min_fam), combine(famA, min_fam)
    put(("H3a", "", "all", "", "U", "verdict"), verdicts["H3a_U"])
    put(("H3a", "", "all", "", "A_min", "verdict"), verdicts["H3a_A"])

    # ---------- H3b ----------
    def t_det(i, x):
        it, v = V[(i, x)]
        want = 1 if lab[i]["rho"] == "C" else 0
        nc = n_c(x)
        lim = nc * P["detect_fraction"]
        t = it.t[it.t <= nc]
        bad = np.flatnonzero(v[:len(t)] != want)
        start = 0 if not len(bad) else bad[-1] + 1
        start = max(start, int(np.searchsorted(t, P["detect_from"])))
        if start < len(t) and t[start] <= lim:
            return float(t[start]), False
        return float(lim), True

    tdet = {}
    for i in lab:
        if lab[i]["rho"] == "U":
            continue
        for x in IX[fam_of(orbits[i]["cell"])]:
            if (i, x) in V:
                tdet[(i, x)] = t_det(i, x)
                put(("T11", i, "orbit", x, "", "t_det"), tdet[(i, x)][0])
                put(("T11", i, "orbit", x, "", "censored"), tdet[(i, x)][1])
    famQ = []
    for g in ALLG:
        IS = ix_of(g)
        cens = np.array([n_c(x) * P["detect_fraction"] for x in IS])

        def Q(a, replicate=True, cens=cens):
            med = np.median(a[0], axis=1)
            mins = np.where(med < cens, med, np.inf).min(1)
            return np.where(np.isfinite(mins), med.max(1) / np.where(np.isfinite(mins), mins, 1), 1.0 if replicate else np.nan)
        for oset in ("S", "W"):
            ids = [i for i in members(g, oset) if all((i, x) in tdet for x in IS)]
            put(("T11", oset, g, "I_X", "", "m_orbits"), len(ids))
            if g.startswith("N="):  # OFLI is outside the common set, reported alone
                of = [i for i in members(g, oset) if (i, "OFLI") in tdet]
                if of:
                    put(("T11", oset, g, "OFLI", "", "M"), np.median([tdet[(i, "OFLI")][0] for i in of]))
                    put(("T11", oset, g, "OFLI", "", "n_censored"), sum(tdet[(i, "OFLI")][1] for i in of))
            if not ids:
                if g in FAMS and oset == "S":
                    put(("H3b", "S", g, "", "Q", "verdict"), NOD)
                    famQ.append(NOD)
                continue
            Mx = np.array([[tdet[(i, x)][0] for x in IS] for i in ids])
            med = np.median(Mx, axis=0)
            for k, x in enumerate(IS):
                put(("T11", oset, g, x, "", "M"), med[k])
                put(("T11", oset, g, x, "", "n_censored"), sum(tdet[(i, x)][1] for i in ids))
                put(("T11", oset, g, x, "", "median_is_censored"), bool(med[k] >= cens[k]))
            if oset != "S":
                continue
            allc = bool((med >= cens).all())
            key = ("H3b", "S", g, "", "Q")
            if allc:
                put(key + ("point",), None)
                v = NOD
            else:
                r = boot(key, [label("H3b", g, "S", "Q")], [Mx], Q, alpha[3])
                v = two(r[0], r[1], r[2], P["q_det"]) if len(ids) >= min_set and r[3] else NOD
            if g in FAMS:
                put(key + ("verdict",), v)
                famQ.append(v)
    verdicts["H3b"] = combine(famQ, min_fam)
    put(("H3b", "", "all", "", "", "verdict"), verdicts["H3b"])

    # ---------- H3c and RP4 slopes ----------
    W0, W1 = P["slope_window"]
    slopes, identified, rates = {}, {}, {}
    for i in lab:
        it = ind4.get(i)
        if it is None:
            continue
        t = it.t
        G = [it.column(f"GALI.gali{k}") for k in (2, 3, 4)]
        if lab[i]["rho"] == "R":
            win = (t >= W0) & (t <= W1)
            s = []
            for g_ in G:
                y = g_[win]
                s.append(float(slope(np.log(t[win]), np.log(y))) if win.sum() >= 2 and np.all(np.isfinite(y) & (y > 0)) else math.nan)
            slopes[i] = s
            for k, (g_, b1) in enumerate(zip(G, s), start=2):
                n = int(win.sum())
                se = None
                if n > 2 and not math.isnan(b1):
                    x, y = np.log(t[win]), np.log(g_[win])
                    res = y - y.mean() - b1 * (x - x.mean())
                    se = math.sqrt(float(res @ res) / (n - 2) / float(((x - x.mean()) ** 2).sum()))
                put(("H3c", i, "orbit", f"se_{k}", "", "value"), se)
            fits = [d for d in (1, 2, 3, 4)
                    if all(abs(s[k - 2] - (0 if k <= d else -2 * (k - d))) <= P["slope_tol"] for k in (2, 3, 4))]
            identified[i] = fits[0] if len(fits) == 1 else "none" if not fits else str(fits)
            for k in (2, 3, 4):
                put(("T12", i, "orbit", f"GALI_{k}", "", "slope"), s[k - 2])
            put(("T12", i, "orbit", "", "", "dimension"), identified[i])
        elif lab[i]["rho"] == "C":
            lam = lab[i]["lam_ref"]
            c = []
            for k, g_ in zip((2, 3, 4), G):
                sel = np.isfinite(g_) & (g_ >= 1e-12) & (g_ <= 1e-3)
                if sel.sum() < 3:
                    continue
                rate = -float(slope(t[sel], np.log(g_[sel])))
                pred = float(sum(lam[0] - lam[j] for j in range(1, k)))
                c.append((k, rate, pred))
                put(("RP4", i, "orbit", f"GALI_{k}", "", "rate"), rate)
                put(("RP4", i, "orbit", f"GALI_{k}", "", "predicted"), pred)
            rates[i] = c
    passed = {i: all(abs(s - e) <= P["slope_tol"] for s, e in zip(slopes[i], (0, -2, -4))) for i in slopes}
    famH = []
    for g in ALLG:
        ids = [i for i in members(g, "R") if i in slopes and ndof(orbits[i]["cell"]) in P["h3c_n"]]
        key = ("H3c", "R", g, "", "")
        res = fraction(key, sum(passed[i] for i in ids), len(ids), alpha[3])
        put(key + ("n_bad_window",), sum(any(math.isnan(s) for s in slopes[i]) for i in ids))
        allr = [i for i in members(g, "R") if i in slopes]
        for d in (1, 2, 3, 4, "none"):
            put(("T12", "R", g, "", f"dimension={d}", "count"), sum(identified[i] == d for i in allr))
        if g in FAMS:
            v = single(res[1], res[2], P["pattern_min"]) if len(ids) >= min_set else NOD
            put(key + ("verdict",), v)
            famH.append(v)
    verdicts["H3c"] = combine(famH, min_fam)
    put(("H3c", "", "all", "", "", "verdict"), verdicts["H3c"])
    put(("H3", "", "all", "", "", "verdict"),
        hypothesis([verdicts[h] for h in ("H3a_U", "H3a_A", "H3b", "H3c")]))

    rp = [i for i in lab if orbits[i]["cell"].startswith("y3") or orbits[i]["cell"] == "y4-n2-w"]
    a = [i for i in rp if i in slopes]
    share = sum(all(lo <= s <= hi for s, (lo, hi) in zip(slopes[i], P["rp4_bands"])) for i in a) / len(a) if a else None
    put(("RP4a", "R", "Y3+y4-n2-w", "", "", "m"), len(a))
    put(("RP4a", "R", "Y3+y4-n2-w", "", "", "share"), share)
    put(("RP4a", "R", "Y3+y4-n2-w", "", "", "pass"), None if share is None else share >= P["rp4_share"])
    c = [i for i in rp if i in rates]
    fit = [i for i in c if rates[i]]
    ok = [i for i in fit if all(abs(float(ratio(r, p)) - 1) <= P["rp4_rate_tol"] for _, r, p in rates[i])]
    share = len(ok) / len(fit) if fit else None
    put(("RP4b", "C", "Y3+y4-n2-w", "", "", "m_with_fit"), len(fit))
    put(("RP4b", "C", "Y3+y4-n2-w", "", "", "m_without_fit"), len(c) - len(fit))
    put(("RP4b", "C", "Y3+y4-n2-w", "", "", "share"), share)
    put(("RP4b", "C", "Y3+y4-n2-w", "", "", "pass"), None if share is None else share >= P["rp4_share"])

    c2 = [i for i in members("y4-n2-w", "W+S")]
    put(("RP4", "C", "y4-n2-w", "", "", "m"), len(c2))
    for k in (0, 1):
        put(("RP4", "C", "y4-n2-w", "", "", f"median_lambda_{k + 1}"),
            np.median([lab[i]["lam_ref"][k] for i in c2]) if c2 else None)

    # ---------- H4 ----------
    clv = {}
    for (base, meth, integ), v in items.items():
        if base == "clv":
            clv.update(v)
    status, hists = {}, {}
    for i, it in clv.items():
        if it.ok:
            status[i] = "kept"
            continue
        reasons = it.c["failure_reasons"]
        if reasons and all("NumericalHealthError: pilot" in r for r in reasons):
            named = {int(x) for r in reasons for x in re.findall(r"orbit (\d+)", r)}
            status[i] = "pilot" if i in named else "kept"
        else:
            status[i] = "other"
    for i, st in status.items():
        if st != "kept" or i not in lab:
            continue
        it = clv[i]
        name = next(n for n in it.o["arrays"] if n.startswith("theta_summary/"))
        cols = it.o["arrays"][name]["columns"]
        s = dict(zip(cols, it.arr(name).ravel()))
        h = it.arr(name.replace("summary", "hist")).astype(float)
        if not (h.sum() > 0):
            status[i] = "other"
            continue
        hists[i] = (h, s, it.c["hist_lo"], it.c["hist_hi"], it.c["hist_bins"])
    bound_cap = {i: it.c["transient_factor"] * it.o["n_star"] > it.o["n_f"]
                 for i, it in clv.items() if "n_star" in it.o and "n_f" in it.o}
    for g in ALLG:
        for oset in "RWSU":
            ids = members(g, oset)
            for st in ("kept", "pilot", "other"):
                put(("T13", oset, g, "clv", "", "n_" + st), sum(status.get(i) == st for i in ids))
            put(("T13", oset, g, "clv", "", "n_missing"), sum(i not in status for i in ids))
            put(("T13", oset, g, "clv", "", "n_cap_bound"), sum(bool(bound_cap.get(i)) for i in ids))
            use = [i for i in ids if i in hists]
            if not use or oset == "U":
                continue
            lo, hi, bins = hists[use[0]][2:]
            assert all(hists[i][2:] == (lo, hi, bins) for i in use), "histogram ranges differ"
            H = sum(hists[i][0] for i in use)
            n = H.sum()
            edges = np.linspace(lo, hi, bins + 1)
            cum = np.cumsum(H)  # cum[k] is the count below edges[k]
            for q in (1, 10, 50, 90):
                target = q / 100 * n
                j = int(np.searchsorted(cum, target))
                if j == 0:
                    x = lo
                elif j > bins:
                    x = hi
                else:
                    x = edges[j - 1] + (target - cum[j - 1]) / H[j] * (edges[j] - edges[j - 1])
                put(("H4", oset, g, "theta_min", f"q{q}", "value"), 10 ** x)
            sel = (edges >= -4 - 1e-9) & (edges <= -1 + 1e-9) & (cum[:-1] > 0)
            put(("H4", oset, g, "theta_min", "cdf_slope_edges_lsq", "value"),
                slope(edges[sel], np.log10(cum[:-1][sel] / n)) if sel.sum() >= 2 else None)
            F = np.interp([-4, -1], edges, cum[:-1] / n)
            put(("H4", oset, g, "theta_min", "cdf_slope_two_point", "value"),
                math.log10(F[1] / F[0]) / 3 if F[0] > 0 else None)
            count = sum(hists[i][1]["count"] for i in use)
            for thr in ("0.01", "0.001"):
                put(("H4", oset, g, "theta_min", f"share_below_{thr}", "value"),
                    sum(hists[i][1]["below_" + thr] for i in use) / count)
            put(("H4", oset, g, "theta_min", "", "n_orbits"), len(use))
    for i, it in clv.items():
        if i in lab:
            if "unstable_count" in it.o:
                put(("T13", i, "orbit", "clv", "", "unstable_count_pilot"), it.o["unstable_count"])
            lam = lab[i]["lam_ref"]
            put(("T13", i, "orbit", "est1", "", "unstable_count"), int((lam >= P["unstable_fraction"] * lam[0]).sum()))

    # ---------- T5 pairing ----------
    for meth in ("L3", "L4", "L4b", "L5", "cqr2", "cqr4"):
        v = find("cqr", meth) if meth.startswith("cqr") else find("est1", meth)
        rec = {}
        for i, it in v.items():
            if i not in lab:
                continue
            lam = (it.cqr()[0] if meth.startswith("cqr") else it.lyap())[it.row(N1)]
            ep = float(np.max(np.abs(lam + lam[::-1])[:len(lam) // 2]))
            if "pair" in it.o["arrays"]:
                a = it.arr("pair")[it.row(N1)]
                rec[i] = (ep, float(a), bool(a > it.o["arrays"]["pair"]["threshold"]))
            else:
                rec[i] = (ep, None, None)
            put(("T5", i, "orbit", meth, "", "eps_pair"), ep)
        for g in cells + NG:
            for oset in "RWSU":
                ids = [i for i in members(g, oset) if i in rec]
                if not ids:
                    continue
                put(("T5", oset, g, meth, "eps_pair", "median"), np.median([rec[i][0] for i in ids]))
                put(("T5", oset, g, meth, "eps_pair", "max"), max(rec[i][0] for i in ids))
                if rec[ids[0]][1] is not None:
                    put(("T5", oset, g, meth, "running_max", "max"), max(rec[i][1] for i in ids))
                    put(("T5", oset, g, meth, "running_max", "share_above"), np.mean([rec[i][2] for i in ids]))

    # ---------- T14 cost, T15 flags and failed chunks ----------
    cost, per = {}, {}
    for c in chunks:
        for o in c["orbit"]:
            for name, d in o["arrays"].items():
                if name.startswith("cost/"):
                    a = Item(c, o, data).arr(name)  # steps, vectors, wall s, thread s, resident bytes
                    s = cost.setdefault(("+".join(c["arms"]), c["cell"].split(":")[0], c["method"]), [0.0, 0.0])
                    s[0] += a[3]
                    s[1] += a[0]
                    cell = c["cell"].split(":")[0]
                    row = [*a[:5], float(ratio(a[3] * 1e9, a[0]))]
                    for g in [cell] + ([] if cell == "controls" else [f"N={ndof(cell)}"]):
                        per.setdefault(("+".join(c["arms"]), g, c["method"]), []).append(row)
    for (arm, cell, meth), (sec, steps) in cost.items():
        put(("T14", arm, cell, meth, "", "thread_ns_per_orbit_step"), float(ratio(sec * 1e9, steps)))
    COST = ["steps", "vectors", "wall_s", "thread_s", "resident_bytes", "thread_ns_per_orbit_step"]
    for (arm, g, meth), rows in per.items():
        put(("T14", arm, g, meth, "median", "n_items"), len(rows))
        for q, v in zip(COST, np.median(np.array(rows), axis=0)):
            put(("T14", arm, g, meth, "median", q), v)
    # continuous over discrete RGS (L4b), per cell and N, on median ns per orbit-step
    ns = lambda rows: np.median(np.array(rows)[:, 5])
    for (arm, g, meth), rows in per.items():
        if meth not in ("cqr2", "cqr4") or not arm.startswith("cqr_"):
            continue
        base = [r for (a2, g2, m2), r in per.items() if g2 == g and m2 == "L4b" and "est1_f" in a2.split("+")]
        if base:
            put(("T14", arm, g, meth, "median", "ratio_over_L4b"), float(ratio(ns(rows), ns(base[0]))))
    failed = [c for c in chunks if c["status"] != "ok"]
    put(("T15", "", "all", "", "", "chunks"), len(chunks))
    put(("T15", "", "all", "", "", "failed_chunks"), len(failed))
    put(("T15", "", "all", "", "", "failed_clv_chunks"), sum(c.get("kind") == "clv" for c in failed))
    flags = {}
    for c in chunks:
        for o in c["orbit"]:
            for f in o.get("flags", []):
                flags[f] = flags.get(f, 0) + 1
    for f, n in flags.items():
        put(("T15", f, "all", "", "", "orbit_items_flagged"), n)

    json.dump(OUT, open(out_path, "w", encoding="utf-8"), indent=1, sort_keys=True, allow_nan=False)
    print(len(OUT), "keys")
    for k in sorted(OUT):
        if k.endswith("||all|||verdict") or re.match(r"H\d\w?\|\|all\|.*verdict$", k):
            print(k, OUT[k])


def selfcheck():
    assert abs(exact(200, 200, 0.05 / 9)[0] - 0.9710) < 5e-5
    assert exact(0, 20, 0.01)[0] == 0 and abs(exact(20, 20, 0.01)[0] - 0.005 ** (1 / 20)) < 1e-12
    assert nearest(np.array([1, 9, 11]), 10) == 2
    assert two(3, 1.5, 4, (3, 1.5)) == SUP and upper(0.81, 0.9, 0.8) == FAL and band(0.4, 0.6, 0.5, 2) == INC
    assert combine([SUP, NOD, NOD], 2) == INC and combine([SUP, FAL, NOD], 2) == FAL


if __name__ == "__main__":
    selfcheck()
    main(*sys.argv[1:])
