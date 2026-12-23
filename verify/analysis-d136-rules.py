"""Independent implementation of the decision rules of p3-higher-dimensions-2 (point values, no bootstrap).

usage: analysis-d136-rules.py <export dir> <parameters.toml> <preregistration.md> <out json>
"""
import os
import sys

for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ[_v] = "2"

import hashlib
import json
import re
import tomllib
from fractions import Fraction

import numpy as np
from scipy.stats import beta

SUP, FAL, INC, ND = "SUPPORTED", "FALSIFIED", "INCONCLUSIVE", "NOT DECIDABLE"
EPS = float(np.finfo(np.float64).eps)  # reading of "effective_eps"


# ---------------------------------------------------------------- rules (pure)
def single(lo, hi, t):
    return SUP if lo >= t else FAL if hi < t else INC


def two(s, lo, hi, tp, tl):
    return SUP if s >= tp and lo >= tl else FAL if hi < tl else INC


def upper(lo, hi, t):
    return SUP if hi <= t else FAL if lo > t else INC


def band(lo, hi, a, b):
    return SUP if a <= lo and hi <= b else FAL if hi < a or lo > b else INC


def h2b(lo, hi, lo0, hi0, e_hi, m_ref, factor, null_band):
    if lo0 > 0 or hi0 < 0:
        return INC
    if (lo > 0 or hi < 0) and min(abs(lo), abs(hi)) >= factor * e_hi:
        return SUP
    if lo <= 0 <= hi and max(abs(lo), abs(hi)) <= null_band * abs(m_ref):
        return FAL
    return INC


def family(verdicts, min_families):
    """verdicts: one per family, ND or None for a family that is not decidable."""
    v = [x for x in verdicts if x not in (None, ND)]
    if len(v) < min_families:
        return INC
    if FAL in v:
        return FAL
    return SUP if all(x == SUP for x in v) else INC


def hypothesis(subs):
    return FAL if FAL in subs else SUP if all(x == SUP for x in subs) else INC


def exact(x, m, a):
    lo = 0.0 if x == 0 else float(beta.ppf(a / 2, x, m - x + 1))
    hi = 1.0 if x == m else float(beta.ppf(1 - a / 2, x + 1, m - x))
    return lo, hi


def selftest():
    assert single(.95, 1, .95) == SUP and single(.5, .95, .95) == INC and single(.5, .9499, .95) == FAL
    assert two(10, 3, 20, 10, 3) == SUP and two(9.99, 5, 20, 10, 3) == INC
    assert two(11, 2.9, 20, 10, 3) == INC and two(2, 1, 3, 10, 3) == INC and two(2, 1, 2.9, 10, 3) == FAL
    assert upper(.1, .8, .8) == SUP and upper(.8, .9, .8) == INC and upper(.81, .9, .8) == FAL
    assert band(.5, 2, .5, 2) == SUP and band(2, 3, .5, 2) == INC and band(2.1, 3, .5, 2) == FAL
    assert band(.1, .49, .5, 2) == FAL
    assert h2b(-.4, -.375, -.1, .1, .125, 1, 3, .05) == SUP      # end nearer 0 equals 3 e_hi
    assert h2b(-.4, -.37, -.1, .1, .125, 1, 3, .05) == INC
    assert h2b(-.05, .05, -.1, .1, .1, 1, 3, .05) == FAL
    assert h2b(-.06, .05, -.1, .1, .1, 1, 3, .05) == INC
    assert h2b(1, 2, .1, .2, .01, 1, 3, .05) == INC          # null contrast excludes 0
    assert family([SUP, SUP, ND], 2) == SUP and family([SUP, ND, ND], 2) == INC
    assert family([FAL, ND, ND], 2) == INC and family([SUP, FAL, SUP], 2) == FAL
    assert family([SUP, INC, SUP], 2) == INC and family([SUP, ND], 1) == SUP
    assert hypothesis([SUP, SUP]) == SUP and hypothesis([SUP, FAL, INC]) == FAL
    assert hypothesis([SUP, INC]) == INC
    lo, hi = exact(200, 200, .05 / 9)
    assert abs(lo - (.05 / 18) ** (1 / 200)) < 1e-10 and hi == 1 and abs(lo - .9710) < 1e-4
    assert exact(0, 20, .05)[0] == 0 and abs(exact(0, 20, .05)[1] - (1 - .025 ** .05)) < 1e-10
    assert nearest_tenth(np.array([1, 2, 3, 30]), 3) == 2   # 3.0 -> 3
    assert nearest_tenth(np.array([2, 4, 30]), 2) == 1      # tie 3: larger step
    t = np.array([1, 10, 100, 1000])
    assert agreement(t, np.array([0, 2, 0, 0.]), 1.0, 1000) == 100
    assert agreement(t, np.array([0, 0, 0, 2.]), 1.0, 1000) == 1000


def nearest_tenth(t, i):
    """index of the recorded step nearest to t[i]/10, tie to the larger step (integer arithmetic)."""
    d = np.abs(10 * t - t[i])
    return int(np.flatnonzero(d == d.min())[-1])


def agreement(t, sigma, limit, n1):
    bad = np.flatnonzero(~(sigma <= limit))
    if len(bad) == 0:
        return int(t[0])
    return int(n1) if bad[-1] == len(t) - 1 else int(t[bad[-1] + 1])


def med(x):
    return float(np.median(x)) if len(x) else None


def ratio(a, b):
    return None if a is None or b is None or b == 0 else a / b


def ls_slope(x, y):
    return float(np.polyfit(x, y, 1)[0])


# ---------------------------------------------------------------- store
class Item:
    def __init__(self, raw, chunk, orbit):
        self.raw, self.chunk, self.orbit = raw, chunk, orbit
        self.step = float(Fraction(chunk["step_time"])) if chunk.get("step_time") else 1.0

    def arr(self, name):
        s = self.orbit["arrays"][name]
        n = int(np.prod(s["shape"]))
        a = np.frombuffer(self.raw, dtype=np.int64 if s["int"] else np.float64, count=n, offset=s["offset"])
        return a.reshape(s["shape"], order="F")

    @property
    def t(self):
        return self.arr("t")

    def lyap(self):
        return self.arr("lyap/" + self.chunk["method"])

    def col(self, name):
        key = "series/" + self.chunk["method"]
        return self.arr(key)[:, self.orbit["arrays"][key]["columns"].index(name)]

    def at(self, n):
        i = np.flatnonzero(self.t == n)
        if len(i) != 1:
            raise SystemExit(f"step {n} not recorded in {self.chunk['file']} ({self.chunk['method']})")
        return int(i[0])


def main(export, par_path, prereg_path, out_path):
    selftest()
    P = {k: v["value"] for k, v in tomllib.load(open(par_path, "rb")).items()}
    index = tomllib.load(open(os.path.join(export, "index.toml"), "rb"))
    panel = tomllib.load(open(os.path.join(export, "panel.toml"), "rb"))
    raw = open(os.path.join(export, "data.bin"), "rb").read()
    out = {}

    def put(item, fam, st, var, q, v):
        key = f"{item}|{fam}|{st}|{var}|{q}"
        assert key not in out, key
        out[key] = v

    text = open(prereg_path, encoding="utf-8", newline="").read().replace("\r\n", "\n")
    selfed = re.sub(r"(?m)^(\| SHA-256 of this file \| ).*( \|)$", r"\1SELF\2", text, count=1)
    computed = hashlib.sha256(selfed.encode()).hexdigest()
    put("meta", "-", "-", "prereg", "header_sha256_match", f"| {computed} |" in text)
    # the panel may have been built under an earlier, accepted version of the file
    put("meta", "-", "-", "prereg", "panel_hash_named_in_file", panel["manifest"]["prereg"]["header_sha256"] in text)

    items, clv = {}, {}
    for c in index["chunk"]:
        for o in c.get("orbit", []):
            for arm in c["arms"]:
                base = re.sub(r"_[mf]$", "", arm)
                it = Item(raw, c, o)
                if base.startswith("clv"):
                    assert o["id"] not in clv
                    clv[o["id"]] = it
                    continue
                if c["status"] != "ok":
                    continue
                key = (o["id"], base, c["method"], c.get("integrator") if base == "hint" or base.startswith("hint_") else None)
                assert key not in items, f"two items for {key}"
                items[key] = it

    def get(oid, arm, method, integ=None):
        return items.get((oid, arm, method, integ))

    N1 = P["N_1"]
    orbits = {o["id"]: o for o in panel["orbit"] if not o.get("control")}
    cells = panel["manifest"]["cell"]
    FAMS = ["y3", "y4", "f3"]
    fam_of = {i: o["cell"].split("-")[0] for i, o in orbits.items()}
    N_of = {i: cells[o["cell"]]["d"] // 2 for i, o in orbits.items()}
    EST = ["L1", "L3", "L4", "L4b", "L5"]

    # ---- labels
    lab, lref = {}, {}
    for i in sorted(orbits):
        it = get(i, "est1", "L5")
        if it is None:
            continue
        t = it.t
        k = it.at(N1)
        kp = nearest_tenth(t, k)
        lam = it.lyap()[:, 0]
        T = t[k] * it.step
        g, gp = T * lam[k], t[kp] * it.step * lam[kp]
        phi = max(P["phi_min"], P["phi_factor"] * np.log(T) / T)
        r = g / gp if gp > 0 else np.nan
        rho = "U"
        if gp > 0:
            if r <= P["regular_ratio"] and lam[k] < phi:
                rho = "R"
            elif r >= P["chaotic_ratio"] and lam[k] >= phi:
                rho = "C"
        L = float(cells[orbits[i]["cell"]]["Lambda_q"])
        scr = lam[it.at(P["t_scr"])]
        c1 = bool(scr / lam[k] <= P["weak_growth"]) if lam[k] != 0 else False
        c2 = bool(lam[k] <= P["weak_quantile_fraction"] * L)
        st = {"R": "R", "U": "U"}.get(rho) or ("W" if c1 or c2 else "S")
        part = ("W1" if c1 else "W2") if st == "W" else None
        lab[i] = {"rho": rho, "set": st, "part": part}
        lref[i] = it.lyap()[k]
        for q, v in [("rho", rho), ("set", st), ("crit1", c1), ("crit2", c2), ("part", part),
                     ("r", float(r) if np.isfinite(r) else None), ("phi", float(phi))]:
            out[f"label|{i}|{q}"] = v

    def members(fam, st):
        return [i for i, l in lab.items() if fam_of[i] == fam and (l["set"] == st or l["part"] == st)]

    for f in FAMS:
        for s in ["R", "W", "S", "U", "W1", "W2"]:
            put("sets", f, s, "-", "m", len(members(f, s)))

    def fraction(item, f, st, var, x, m, mh, rule=None):
        put(item, f, st, var, "x", int(x))
        put(item, f, st, var, "m", int(m))
        if m == 0:
            return ND
        lo, hi = exact(int(x), m, 0.05 / mh)
        put(item, f, st, var, "value", x / m)
        put(item, f, st, var, "lo", lo)
        put(item, f, st, var, "hi", hi)
        v = ND if m < P["min_set"] or rule is None else rule(x / m, lo, hi)
        if rule is not None:
            put(item, f, st, var, "verdict", v)
        return v

    mh1, _, mh3 = P["m_h"]

    # ---- H1a, H1b
    for name, methods in [("H1a", ["L3", "L4", "L4b", "L5"]), ("H1b", ["L1", "L5"])]:
        vs = []
        for f in FAMS:
            vals = []
            for i, l in lab.items():
                if fam_of[i] != f or l["rho"] not in "RC":
                    continue
                its = [get(i, "est1", m) for m in methods]
                if any(x is None for x in its):
                    continue
                M = np.array([x.lyap()[x.at(N1), :1 if name == "H1b" else None] for x in its])
                d = float(np.max(M.max(0) - M.min(0)))
                out[f"{name}_delta|{i}"] = d
                vals.append(d <= P["delta_qr_max"])
            vs.append(fraction(name, f, "eligible", "all", sum(vals), len(vals), mh1,
                               lambda s, lo, hi: single(lo, hi, P["f_min"])))
        put(name, "all", "eligible", "all", "verdict", family(vs, P["min_families"]))

    # ---- n_agr, R(n_H2)
    nagr, Rn, sig = {}, {}, {}
    for i in lab:
        its = [get(i, "est2_" + m.lower(), m) for m in EST]
        if any(x is None for x in its):
            continue
        t = its[0].t
        keep = t <= N1
        assert all(np.array_equal(x.t, t) for x in its)
        t = t[keep]
        S = [x.lyap()[keep] for x in its]
        first = np.array([s[:, 0] for s in S])
        sigma = first.max(0) - first.min(0)
        rest = np.array([s for s, m in zip(S, EST) if m != "L1"])
        if rest.shape[2] > 1:
            sigma = np.maximum(sigma, np.max(rest[:, :, 1:].max(0) - rest[:, :, 1:].min(0), axis=1))
        lr = lref[i][0]
        nagr[i] = agreement(t, sigma, P["agree_tol"] * lr, N1)
        out[f"n_agr|{i}"] = nagr[i]
        k = its[0].at(P["n_h2"])
        sig[i] = float(sigma[k])
        Rn[i] = float(sigma[k] / lr)

    for f in FAMS:
        for w in ["W", "W1", "W2"]:
            a = [nagr[i] for i in members(f, w) if i in nagr]
            b = [nagr[i] for i in members(f, "S") if i in nagr]
            put("H1c", f, w, "all", "m", len(a))
            put("H1c", f, w, "all", "m_S", len(b))
            put("H1c", f, w, "all", "median_W", med(a))
            put("H1c", f, w, "all", "median_S", med(b))
            put("H1c", f, w, "all", "Q_agr", ratio(med(a), med(b)))
            a = [Rn[i] for i in members(f, w) if i in Rn]
            b = [Rn[i] for i in members(f, "S") if i in Rn]
            put("H2a", f, w, "all", "m", len(a))
            put("H2a", f, w, "all", "m_S", len(b))
            put("H2a", f, w, "all", "M_W", med(a))
            put("H2a", f, w, "all", "M_S", med(b))
            put("H2a", f, w, "all", "M_W/M_S", ratio(med(a), med(b)))
        r = [sig[i] for i in members(f, "R") if i in sig]
        put("H2a", f, "R", "all", "m", len(r))
        put("H2a", f, "R", "all", "median_sigma", med(r))

    # ---- H2b
    T = P["T_f_integrator"]

    def lam_at(it, time):
        n = round(time / it.step)
        assert abs(n * it.step - time) < 1e-9
        return it.lyap()[it.at(n), 0]

    def hint(i, integ):
        arm = "hint_" + integ.split("/")[-1]
        it = get(i, arm, "L5", integ)
        return None if it is None else float(lam_at(it, T))

    def estimator(i, e):
        it = get(i, "cqr", "cqr4") if e == "cqr4" else get(i, "est1", e)
        if it is None:
            return None
        if e == "cqr4":
            return float(it.col("lambda1")[it.at(round(T / it.step))])
        return float(lam_at(it, T))

    ref = "KahanLi,8,1/40"
    arms = sorted({k[3] for k in items if k[1].startswith("hint_")})
    for s in ["W", "S"]:
        A = members("f3", s)
        rows = []
        for i in A:
            v = [hint(i, ref), hint(i, P["effect_arm"]), hint(i, P["null_arm"])]
            v += [estimator(i, e) for e in ["L5", "L1", "L3", "L4", "L4b", "cqr4"]]
            if all(x is not None for x in v):
                rows.append(v)
        put("H2b", "f3", s, "all", "m", len(rows))
        if rows:
            M = np.array(rows)
            put("H2b", "f3", s, "all", "m_ref", float(M[:, 0].mean()))
            put("H2b", "f3", s, "all", "d", float((M[:, 1] - M[:, 0]).mean()))
            put("H2b", "f3", s, "all", "d_0", float((M[:, 2] - M[:, 0]).mean()))
            put("H2b", "f3", s, "all", "E_eff", float(max(abs((M[:, j] - M[:, 3]).mean()) for j in range(4, 9))))
        for a in arms:
            v = [(hint(i, a), hint(i, ref)) for i in A]
            v = [x for x in v if None not in x]
            if v and a != ref:
                put("H2b", "f3", s, "arm " + a, "d", float(np.mean([x - y for x, y in v])))
                put("H2b", "f3", s, "arm " + a, "m", len(v))

    # ---- H2c
    f3 = [i for i in lab if fam_of[i] == "f3"]
    hs = [10, 20, 40]

    def bias(i, arm, q, time):
        method = "cqr2_h10" if (q == 2 and arm == "hcqr_10") else f"cqr{q}"
        a, b = get(i, arm, method), get(i, arm, "L5")
        if a is None or b is None:
            return None
        n = round(time / b.step)
        ka = a.at(n)
        d = b.lyap().shape[1]
        c = np.array([a.col(f"lambda{j + 1}")[ka] for j in range(d)])
        return float(np.max(np.abs(c - b.lyap()[b.at(n)])))

    for tag, time in [("Tc", P["T_c"]), ("Tc_reported", P["T_c_reported"])]:
        for s in ["pooled", "R", "W", "S", "U"]:
            A = f3 if s == "pooled" else [i for i in f3 if lab[i]["set"] == s]
            for q in (2, 4):
                rows = [[bias(i, f"hcqr_{h}", q, time) for h in hs] for i in A]
                rows = [r for r in rows if None not in r]
                put("H2c", "f3", s, f"q{q}_{tag}", "m", len(rows))
                if rows:
                    md = np.median(np.array(rows), axis=0)
                    for h, v in zip(hs, md):
                        put("H2c", "f3", s, f"q{q}_{tag}", f"median_b_1/{h}", float(v))
                    put("H2c", "f3", s, f"q{q}_{tag}", "slope",
                        ls_slope(np.log([1 / h for h in hs]), np.log(md)) if np.all(md > 0) else None)
            rows = [[bias(i, "hcqr_pefrl_20", 4, time), bias(i, "hcqr_20", 4, time)] for i in A]
            rows = [r for r in rows if None not in r]
            put("H2c", "f3", s, f"rho_{tag}", "m", len(rows))
            if rows:
                md = np.median(np.array(rows), axis=0)
                put("H2c", "f3", s, f"rho_{tag}", "rho_int", ratio(float(md[0]), float(md[1])))

    # ---- verdicts (table V1)
    budgets = P["budgets"]

    def n_res(k):
        return np.inf if k < 3 else (P["floor_factor"] * 2 * k * EPS) ** (-1 / (2 * (k - 2)))

    Nc = {x: P["N_c"] for x in ["GALI_2", "MEGNO", "FLI", "OFLI"]}
    for k in (3, 4):
        Nc[f"GALI_{k}"] = max(b for b in budgets if b <= n_res(k))
    for x, v in Nc.items():
        put("H3", "-", "-", x, "N_c", int(v))

    def IX(i):
        return ["GALI_2", "GALI_3", "GALI_4", "MEGNO", "FLI"] + (["OFLI"] if fam_of[i] == "f3" else [])

    def verdicts(i, X):
        """(t, verdict array): 1 chaotic, 0 regular, -1 undecided."""
        if X.startswith("GALI") and X != "GALI_2":
            it = get(i, "ind4", "ga4_" + ("f" if fam_of[i] == "f3" else "m"))
        else:
            it = get(i, "ind2", "tg_" + ("f" if fam_of[i] == "f3" else "m"))
        if it is None:
            return None
        t = it.t
        if X.startswith("GALI"):
            k = int(X[-1])
            g = it.col("SALI.sali" if k == 2 else f"GALI.gali{k}")
            v = (g <= P["zeta"] * t.astype(float) ** (-2 * (k - 2))).astype(int)
            bad = ~np.isfinite(g)
            if k >= 3:
                bad |= (g < 2 * k * EPS) & (t > n_res(k))
        else:
            c = it.col({"FLI": "FLI.fli", "OFLI": "OFLI.ofli", "MEGNO": "MEGNO.Ybar20_1"}[X])
            p = c[[nearest_tenth(t, j) for j in range(len(t))]]
            with np.errstate(all="ignore"):
                v = (c / p >= P["ratio_chaotic"]).astype(int)
            bad = ~np.isfinite(c) | ~np.isfinite(p) | ~(p > 0)
        v[bad] = -1
        return t, v

    at_b, tdet = {}, {}
    frac = P["detect_fraction"]
    for i, l in lab.items():
        for X in IX(i):
            r = verdicts(i, X)
            if r is None:
                continue
            t, v = r
            j = int(np.searchsorted(t, P["b_primary"]))
            at_b[i, X] = int(v[j])
            out[f"verdict_b|{i}|{X}"] = int(v[j])
            if l["rho"] not in "RC":
                continue
            want = 1 if l["rho"] == "C" else 0
            keep = t <= Nc[X]
            tk, ok = t[keep], v[keep] == want
            wrong = np.flatnonzero(~ok)
            start = 0 if len(wrong) == 0 else wrong[-1] + 1
            start = max(start, int(np.searchsorted(tk, P["detect_from"])))
            cens = Nc[X] * frac
            val = float(tk[start]) if start < len(tk) and tk[start] <= cens else float(cens)
            tdet[i, X] = val
            out[f"tdet|{i}|{X}"] = val

    # ---- H3a
    for f in FAMS:
        X = ["GALI_2", "GALI_3", "GALI_4", "MEGNO", "FLI"] + (["OFLI"] if f == "f3" else [])
        for s in ["W", "S", "W1", "W2"]:
            D = [i for i in members(f, s) if all(at_b.get((i, x), -1) >= 0 for x in X)]
            V = np.array([[at_b[i, x] for x in X] for i in D])
            x = int(sum(len(set(row)) > 1 for row in V))
            rule = (lambda val, lo, hi: two(val, lo, hi, *P["u"])) if s == "W" else None
            fraction("H3a", f, s, "U", x, len(D), mh3, rule)
            put("H3a", f, s, "A_min", "m", len(D))
            if D:
                put("H3a", f, s, "A_min", "value",
                    float(min(np.mean(V[:, a] == V[:, b]) for a in range(len(X)) for b in range(a + 1, len(X)))))
    vs = [out.get(f"H3a|{f}|W|U|verdict", ND) for f in FAMS]
    put("H3a", "all", "W", "U", "verdict", family(vs, P["min_families"]))

    # ---- H3b
    for f in FAMS:
        X = ["GALI_2", "GALI_3", "GALI_4", "MEGNO", "FLI"] + (["OFLI"] if f == "f3" else [])
        for s in ["S", "W"]:
            D = [i for i in members(f, s) if all((i, x) in tdet for x in X)]
            put("H3b", f, s, "all", "m", len(D))
            if not D:
                continue
            M = {x: med([tdet[i, x] for i in D]) for x in X}
            for x in X:
                put("H3b", f, s, x, "median", M[x])
            un = [M[x] for x in X if M[x] < Nc[x] * frac]
            put("H3b", f, s, "all", "Q_det", max(M.values()) / min(un) if un else None)

    # ---- H3c, RP4
    win = P["slope_window"]

    def gali(i):
        it = get(i, "ind4", "ga4_" + ("f" if fam_of[i] == "f3" else "m"))
        return None if it is None else (it.t, [it.col(f"GALI.gali{k}") for k in P["gali_orders"]])

    slopes = {}
    for i, l in lab.items():
        r = gali(i)
        if l["rho"] != "R" or r is None:
            continue
        t, G = r
        w = (t >= win[0]) & (t <= win[1])
        sl = [ls_slope(np.log(t[w]), np.log(g[w])) if np.all(np.isfinite(g[w]) & (g[w] > 0)) else None for g in G]
        slopes[i] = sl
        fit = "none"
        if None not in sl:
            for s in (1, 2, 3, 4):
                if all(abs(v - (0 if k <= s else -2 * (k - s))) <= P["slope_tol"] for v, k in zip(sl, P["gali_orders"])):
                    fit = s
                    break
        out[f"slopes|{i}"] = sl
        out[f"torus_dim|{i}"] = fit

    def passes(sl):
        return None not in sl and all(abs(v - t) <= P["slope_tol"] for v, t in zip(sl, (0, -2, -4)))

    vs = []
    for f in FAMS:
        D = [i for i in slopes if fam_of[i] == f and N_of[i] in P["h3c_n"]]
        vs.append(fraction("H3c", f, "R", "all", sum(passes(slopes[i]) for i in D), len(D), mh3,
                           lambda val, lo, hi: single(lo, hi, P["pattern_min"])))
    put("H3c", "all", "R", "all", "verdict", family(vs, P["min_families"]))

    rp = [i for i in lab if fam_of[i] == "y3" or orbits[i]["cell"] == "y4-n2-w"]
    a = [i for i in rp if i in slopes]
    xa = sum(None not in slopes[i] and all(lo <= v <= hi for v, (lo, hi) in zip(slopes[i], P["rp4_bands"])) for i in a)
    xb = mb = nofit = 0
    for i in rp:
        r = gali(i)
        if lab[i]["rho"] != "C" or r is None:
            continue
        t, G = r
        lam = lref[i]
        fits = []
        for g, k in zip(G, P["gali_orders"]):
            w = np.isfinite(g) & (g >= 1e-12) & (g <= 1e-3)  # RP4 text: fixed window of the rate fit
            if w.sum() >= 3:
                c = -ls_slope(t[w].astype(float), np.log(g[w]))
                pred = float(sum(lam[0] - lam[j] for j in range(1, k)))
                out[f"rp4b_rate|{i}|{k}"] = c
                out[f"rp4b_pred|{i}|{k}"] = pred
                fits.append(pred > 0 and abs(c / pred - 1) <= P["rp4_rate_tol"])
        mb += 1
        nofit += not fits
        xb += bool(fits) and all(fits)
    for part, x, m in [("RP4a", xa, len(a)), ("RP4b", xb, mb)]:
        put(part, "y3+y4-n2-w", "R" if part == "RP4a" else "C", "all", "x", int(x))
        put(part, "y3+y4-n2-w", "R" if part == "RP4a" else "C", "all", "m", int(m))
        put(part, "y3+y4-n2-w", "R" if part == "RP4a" else "C", "all", "share", x / m if m else None)
        put(part, "y3+y4-n2-w", "R" if part == "RP4a" else "C", "all", "verdict",
            ND if not m else "PASS" if x / m >= P["rp4_share"] else "FAIL")
    put("RP4b", "y3+y4-n2-w", "C", "all", "no_fit", int(nofit))

    # ---- H4
    def kept(i):
        c = clv[i].chunk
        if c["status"] == "ok":
            return True
        why = c.get("failure_reasons", [])
        return bool(why) and all("NumericalHealthError: pilot " in w for w in why) \
            and not any(re.search(rf"\borbit {i}\b", w) for w in why)

    for cell in sorted({o["cell"] for o in orbits.values()}):
        for s in ["W", "S", "R"]:
            ids = [i for i, l in lab.items() if orbits[i]["cell"] == cell and l["set"] == s and i in clv]
            ids = [i for i in ids if kept(i)]
            put("H4", cell, s, "all", "m", len(ids))
            if not ids:
                continue
            hist = sum(clv[i].arr("theta_hist/" + clv[i].chunk["method"]) for i in ids).astype(float)
            c = clv[ids[0]].chunk
            edges = np.linspace(c["hist_lo"], c["hist_hi"], c["hist_bins"] + 1)
            assert len(hist) == c["hist_bins"] + 2  # underflow, bins, overflow
            total = hist.sum()
            put("H4", cell, s, "all", "count", int(total))
            if total == 0:
                continue
            cum = np.cumsum(hist)[:-1]  # count below each edge
            for p in (0.01, 0.1, 0.5, 0.9):
                target = p * total
                j = int(np.searchsorted(cum, target))
                if j == 0:
                    v = edges[0]
                elif j == len(edges):
                    v = edges[-1]
                else:
                    v = edges[j - 1] + (edges[j] - edges[j - 1]) * (target - cum[j - 1]) / (cum[j] - cum[j - 1])
                put("H4", cell, s, "all", f"q{round(100 * p)}", float(10 ** v))
            w = (edges >= -4 - 1e-9) & (edges <= -1 + 1e-9) & (cum > 0)
            put("H4", cell, s, "all", "cdf_slope",
                ls_slope(edges[w], np.log10(cum[w] / total)) if w.sum() >= 2 else None)

    with open(out_path, "w", encoding="utf-8") as fh:
        json.dump(out, fh, indent=0, sort_keys=True, allow_nan=False)
    print(len(out), "keys;", "prereg hash match:", out["meta|-|-|prereg|header_sha256_match"])


if __name__ == "__main__":
    if sys.argv[1:] == ["--selftest"]:
        selftest()
        print("self-test ok")
    elif len(sys.argv) == 5:
        main(*sys.argv[1:])
    else:
        raise SystemExit(__doc__)
