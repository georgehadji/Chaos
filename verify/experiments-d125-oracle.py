"""O29 (Amendment D125): independent reimplementation of the `systems` panel draw, Python standard library only.

    python -I verify/experiments-d125-oracle.py --panel P.toml --pools P.toml.pools.toml --block BLOCK.toml [--generator generator.txt]

Written from the text of Amendment D125 (E46 to E54, R31 to R33) and the base sections E14, E16; reads the class pools from the sidecar, the
cell table from the panel manifest and the flow windows from the panel block of the preregistration (the manifest does not hold them).
Rebuilds: the points of every map cell, the accepted starts and the consumed pairs of the flow cells, the draws, ids, seeds, D flags, the
exact decimal texts of the starts, the controls' exact exponents and the SHA-256 of the class-bit vector. Output: one line per check
`<id> | quantity | value | bound | PASS/FAIL/INFO`, a final count; exit 1 on any FAIL.

Generator (O23, read again at stage 04): state = (seed << 1) | 1 mod 2^128, multiplier 0x45a31efc5a35d971261fd0407a968add, each draw multiplies the
state mod 2^128 and returns the high 64 bits; uniform = (low 52 bits of the word) * 2^-52; checked against 1000 library numbers by --generator.
Per-orbit seed: SplitMix64 mix of (SplitMix64 mix of the run seed) + id (tangent-core rule, E16; not in the text of this amendment: inferred as in D94).
"""
import argparse, hashlib, sys, tomllib
from decimal import Decimal, getcontext
from fractions import Fraction
import math

getcontext().prec = 120
M64 = (1 << 64) - 1
MULT = 0x45A31EFC5A35D971261FD0407A968ADD
RES = []


def chk(id_, qty, val, bound, ok=None, info=False):
    st = "INFO" if info else ("PASS" if ok else "FAIL")
    RES.append(st)
    print("%s | %s | %s | %s | %s" % (id_, qty, val, bound, st))


def zero(id_, qty, ndiff, total):
    chk(id_, "%s (of %d)" % (qty, total), ndiff, "0", ndiff == 0 and total > 0)


class Gen:
    def __init__(self, seed):
        self.s = ((seed << 1) | 1) % (1 << 128)

    def word(self):
        self.s = (self.s * MULT) % (1 << 128)
        return self.s >> 64

    def uniform(self):
        return (self.word() & ((1 << 52) - 1)) * 2.0 ** -52


def sha_seed(text):
    return int.from_bytes(hashlib.sha256(text.encode("utf-8")).digest()[:8], "big")


def stream(text):
    return Gen(sha_seed(text))


def splitmix(x):
    x = (x + 0x9E3779B97F4A7C15) & M64
    z = ((x ^ (x >> 30)) * 0xBF58476D1CE4E5B9) & M64
    z = ((z ^ (z >> 27)) * 0x94D049BB133111EB) & M64
    return z ^ (z >> 31)


def orbit_seed(run_seed, oid):
    return splitmix((splitmix(run_seed) + oid) & M64)


def generator_check(path):
    rows = [l.split() for l in open(path, encoding="utf-8") if l.strip() and not l.startswith("#")]
    nu = nl = n_u = n_f = 0
    for sd in sorted({int(r[0]) for r in rows}):
        g = Gen(sd)
        w = [g.word() for _ in range(250)]
        for r in rows:
            if int(r[0]) != sd:
                continue
            i = int(r[2]) - 1
            if r[1] == "u64":
                n_u += 1
                nu += w[i] == int(r[3])
            else:
                n_f += 1
                nl += (w[i] & ((1 << 52) - 1)) * 2.0 ** -52 == float(r[3])
    chk("O23-gen-u64", "64-bit words equal to the library's", "%d/%d" % (nu, n_u), "all", nu == n_u and n_u > 0)
    chk("O23-gen-f64", "uniform = low 52 bits * 2^-52 equals the library's Float64", "%d/%d" % (nl, n_f), "all", nl == n_f and n_f > 0)


def fy(cands, n, g):
    """partial Fisher-Yates of E14: j = t + floor(u (M - t + 1)), 1-based; returns the drawn items in order"""
    c = list(cands)
    M = len(c)
    out = []
    for t in range(1, min(n, M) + 1):
        u = g.uniform()
        j = t + int(u * (M - t + 1))
        c[t - 1], c[j - 1] = c[j - 1], c[t - 1]
        out.append(c[t - 1])
    return out


def dec_pi():
    def atan_inv(n):
        x = Decimal(1) / n
        s = t = x
        k = 1
        while abs(t) > Decimal(10) ** -110:
            t = -t * x * x
            k += 2
            s += t / k
        return s
    return 16 * atan_inv(5) - 4 * atan_inv(239)


TWO_PI = 2 * dec_pi()


def rat(s):
    s = str(s).strip()
    if "/" in s:
        a, b = s.split("/")
        return Fraction(Decimal(a)) / Fraction(Decimal(b))
    return Fraction(Decimal(s))


def dec(x):  # exact Decimal of a Fraction or float (120 digits is enough for the quotients used)
    if isinstance(x, Fraction):
        return Decimal(x.numerator) / Decimal(x.denominator)
    return Decimal(x)


def runs_ids(runs):
    out = []
    for a, b in runs:
        out.extend(range(a, b + 1))
    return out


def hh_p1(E, q2, p2):
    """binary64 evaluation of p1 = sqrt(2 (E - p2^2 / 2 - U(q2))), U(q2) = q2^2 / 2 - q2^3 / 3 (henon-heiles Eq. 7); None when not accepted"""
    r = 2 * (E - p2 * p2 / 2 - (q2 * q2 / 2 - q2 * q2 * q2 / 3))
    if not (r > 0 and abs(q2) <= 1):
        return None
    return math.sqrt(r)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--panel"); ap.add_argument("--pools"); ap.add_argument("--block"); ap.add_argument("--generator")
    a = ap.parse_args()
    if a.generator:
        generator_check(a.generator)
    if not a.panel:
        return
    P = tomllib.load(open(a.panel, "rb")); Q = tomllib.load(open(a.pools, "rb")); B = tomllib.load(open(a.block, "rb"))
    man = P["manifest"]; seed = man["inputs"]["seed"]; orbs = P["orbit"]
    cell_order, order = man["cell_order"], man["draw_order"]
    cls = man["inputs"]["classes"]                                  # regular, weak, strong -> class ids
    bycid = {c["id"]: c for c in B["cell"]}
    chk("O29", "inputs: cells %s, classes %s, seed %d, orbits %d" % (",".join(cell_order), ",".join(order), seed, len(orbs)), "-", "-", info=True)
    chk("O29", "block cell ids equal the manifest cell order", ",".join(bycid), ",".join(cell_order), list(bycid) == cell_order)
    pts, starts, nd_p = {}, {}, 0
    nbit = nbound = nsha = ncons = 0
    for cid in cell_order:
        m = man["cell"][cid]; c = bycid[cid]; kind = m["kind"]; M = m["n_start"]
        text = "chaoslab-screen-md-1|%d|%s" % (seed, cid)
        g = stream(text)
        if kind == "froeschle":
            d = 4
        elif kind == "chain":
            d = 2 * int(m["param"].split(";")[0])
        else:
            d = 4
        chk("O29", "%s: dimension from kind and parameter text equals the manifest's" % cid, d, m["d"], d == m["d"])
        if kind != "henon_heiles":
            pts[cid] = [[float(TWO_PI * dec(g.uniform())) for _ in range(d)] for _ in range(M)]
            inr = all(0.0 <= v < 2 * math.pi + 1e-15 and v < float(TWO_PI) + 1e-300 for p in pts[cid] for v in p)
            chk("O29", "%s: %d points of d = %d, all coordinates in [0, 2 pi)" % (cid, M, d), inr, "true", inr)
        else:
            E = float(dec(rat(m["param"])))
            lo1, hi1, lo2, hi2 = (rat(c[k]) for k in ("q2_lo", "q2_hi", "p2_lo", "p2_hi"))
            acc, pairs, rej, exact_ok = [], 0, 0, 0
            while len(acc) < M and pairs < 1000 * M:
                u1, u2 = g.uniform(), g.uniform(); pairs += 1
                q2 = float(dec(lo1) + (dec(hi1) - dec(lo1)) * dec(u1))
                p2 = float(dec(lo2) + (dec(hi2) - dec(lo2)) * dec(u2))
                p1 = hh_p1(E, q2, p2)
                if p1 is None:
                    rej += 1
                    continue
                acc.append([0.0, q2, p1, p2])
            pts[cid] = acc
            zero("O29", "%s: pairs consumed %d, rejected %d against the manifest's %d, %d" % (cid, pairs, rej, m["pairs_consumed"], m["pairs_rejected"]),
                 int(pairs != m["pairs_consumed"]) + int(rej != m["pairs_rejected"]), 1)
        # the class-bit vector hash (one byte per point: 0x01 regular, 0x02 chaotic, 0x04 weak, 0x08 strong; the reading of D94 R23)
        sc = Q["cell"][cid]
        bits = bytearray(sc["points"])
        for nm, bit in (("regular", 1), ("chaotic", 2), ("weak", 4), ("strong", 8)):
            for j in runs_ids(sc[nm]):
                bits[j - 1] |= bit
        okh = hashlib.sha256(bytes(bits)).hexdigest() == sc["bits_sha256"]
        chk("O29", "%s: SHA-256 of the class-bit vector rebuilt from the run-length lists equals bits_sha256" % cid, okh, "true", okh)
        cnt = {nm: len(runs_ids(sc[nm])) for nm in ("regular", "chaotic", "weak", "strong")}
        okc = all(cnt[nm] == m[nm] for nm in cnt) and sc["points"] == M
        chk("O29", "%s: pool counts %s equal the manifest's" % (cid, cnt), okc, "true", okc)
    # draws, ids, D, seeds
    want, oid = [], 0
    for cid in cell_order:
        m = man["cell"][cid]; sc = Q["cell"][cid]
        for role in ("regular", "weak", "strong"):
            cid_cls = cls[role]
            pool = runs_ids(sc[role])
            size = m["class"][cid_cls]["size"]
            g = stream("chaoslab-panel-md-1|%d|%s|%s" % (seed, cid, cid_cls))
            drawn = fy(pool, size, g) if size > 0 else []
            n = len(drawn); f = rat(m["class"][cid_cls]["d_fraction"])
            mD = min(n, max(m["d_min"], math.floor(f * n + Fraction(1, 2)))) if n > 0 else 0
            Dsel = set(fy(range(1, n + 1), mD, stream("chaoslab-d-md-1|%d|%s|%s" % (seed, cid, cid_cls)))) if n > 0 else set()
            status = "not drawn" if size == 0 else "populated" if n == size else "empty" if n == 0 else "short"
            ms = m["class"][cid_cls]
            zero("O29", "%s/%s: status, drawn %d, pool %d, in_D %d against the manifest" % (cid, cid_cls, n, len(pool), len(Dsel)),
                 int(ms["status"] != status or ms["drawn"] != n or ms["pool"] != len(pool) or ms["in_D"] != len(Dsel)), 1)
            for t, j in enumerate(drawn, 1):
                oid += 1
                want.append((oid, cid, cid_cls, t, j, t in Dsel, sha_seed("chaoslab-panel-md-1|%d|%s|%s" % (seed, cid, cid_cls))))
    drawn_orbs = [o for o in orbs if not o["control"]]
    chk("O29", "number of drawn orbits", len(drawn_orbs), len(want), len(drawn_orbs) == len(want))
    nd = {"id": 0, "cell": 0, "class": 0, "draw_index": 0, "point_id": 0, "in_D": 0, "cell_seed": 0, "orbit_seed": 0, "run_seed": 0, "start": 0, "start_dec": 0, "system": 0}
    seen = set(); dup = 0
    for o, (i, cid, cc, t, j, inD, cs) in zip(drawn_orbs, want):
        nd["id"] += o["id"] != i; nd["cell"] += o["cell"] != cid; nd["class"] += o["class"] != cc; nd["draw_index"] += o["draw_index"] != t
        nd["point_id"] += o["point_id"] != j; nd["in_D"] += o["in_D"] != inD; nd["cell_seed"] += o["cell_seed"] != str(cs)
        nd["orbit_seed"] += o["orbit_seed"] != str(orbit_seed(seed, i)); nd["run_seed"] += o["run_seed"] != str(seed)
        want_start = pts[cid][j - 1]
        nd["start"] += list(o["start"]) != want_start
        nd["start_dec"] += any(Decimal(s) != Decimal(v) for s, v in zip(o["start_dec"], o["start"])) or len(o["start_dec"]) != len(o["start"])
        nd["system"] += o["system"] != man["cell"][cid]["kind"]
        key = tuple(o["start"]); dup += key in seen; seen.add(key)
    for k, v in nd.items():
        zero("O29", "orbits: %s differs from the rebuilt value" % k, v, len(drawn_orbs))
    zero("O29", "orbits: two panel starts equal as binary64 vectors", dup, len(drawn_orbs))
    ids = [o["id"] for o in orbs]
    okid = ids == list(range(1, len(orbs) + 1)) and all(o["control"] for o in orbs[len(drawn_orbs):])
    chk("O29", "ids run 1 to N without a gap, controls last", okid, "true", okid)
    # controls (E54): exact exponents at 120 digits rounded once, descending
    nctl = 0
    for o, c in zip(orbs[len(drawn_orbs):], man["control"]):
        kd = c["kind"]
        if kd == "y5":
            mu = [str(x) for x in B_control(B, c["id"])["mu"]]
            ex = [x for m_ in mu for x in (dec(rat(m_)).ln(), -dec(rat(m_)).ln())]
        else:
            ctl = B_control(B, c["id"]); K = dec(rat(ctl["K"])); N = int(ctl["N"])
            x = ((2 + K + ((2 + K) ** 2 - 4).sqrt()) / 2).ln()
            ex = [x] * N + [-x] * N
        ex = sorted((float(v) for v in ex), reverse=True)
        nctl += list(o["exact_exponents"]) != ex or list(c["exact_exponents"]) != ex or o["control_kind"] != kd or len(ex) != o["dimension"]
    zero("O29", "controls: exact exponents (256-bit rule, 120 digits here), descending, d values", nctl, len(man["control"]))
    print("TOTAL | %d checks | PASS %d | FAIL %d | INFO %d" % (len(RES), RES.count("PASS"), RES.count("FAIL"), RES.count("INFO")))
    sys.exit(1 if "FAIL" in RES else 0)


def B_control(B, cid):
    return next(c for c in B["control"] if c["id"] == cid)


main()
