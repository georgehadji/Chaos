"""O33 and D136n: the results and tables of the module against the oracle.  python -I analysis-d136-compare.py <module out dir> <oracle json> <module replicates> [mismatch lines]
Decision statistics: value and count within 1e-9 (relative), exact interval within 1e-9, bootstrap ends within 5 Monte Carlo standard errors of the difference (the two streams differ).
Tables: every number of a table row must be a value of the oracle for that table (12 significant digits); the rest is listed, since it has no oracle or is a defect."""
import json, math, re, sys, collections
out, orc, B = sys.argv[1], json.load(open(sys.argv[2])), int(sys.argv[3])
show = int(sys.argv[4]) if len(sys.argv) > 4 else 20
res = json.load(open(out + "/p3-higher-dimensions-2-results.json", encoding="utf-8"))
SET = {"all": "R+W+S+U"}
def sh(g): m, s, h = g.split(","); return {"KahanLi": "K", "PEFRL": "P", "Leapfrog": "L"}[m] + h
def key(s):
    it, f, st, v = s["item"], s["family"], s["set"], s["variant"]
    part = st if v in ("all",) else st.replace("W", v, 1)
    if it in ("f_a", "f_b"): return ("H1a" if it == "f_a" else "H1b") + f"|R+W+S|{f}|||", "point", "m"
    if it == "Q_agr": return f"H1c|{part}|{f}||Q_agr|", "point", ("m_W", "m_S")
    if it == "M_W": return f"H2a|{part}|{f}||M_W|", "point", ("m_W",)
    if it == "M_ratio": return f"H2a|{part}|{f}||M_W/M_S|", "point", ("m_W", "m_S") if v == "all" else (f"H2a|{v}|{f}||M_W|m_W", f"H2a|W/S|{f}||M_W/M_S|m_S")
    if it == "E_eff_order2": return f"H2b|{st}|{f}|cqr2|E_eff|", "point", None
    if it == "slope_dev": return f"T7|{st}|{f}|{v}|slope|", "point", None
    if it == "d" and v == "all": return f"H2b|{st}|{f}|Leapfrog,DKD,1/10|d|", "point", None
    if it == "d0": return f"H2b|{st}|{f}|KahanLi,8,1/10|d0|", "point", None
    if it == "E_eff": return f"H2b|{st}|{f}||E_eff|", "point", None
    if it == "m_a": return f"T7|{st}|{f}|{v}|m_a|", "value", None
    if it == "Q_conv": return f"H1c|{st}|{f}||Q_conv|", "point", None
    if it == "sigma_median": return f"H2a|R|{f}||sigma_median|", "point", None
    if it == "d": return f"H2b|{st}|{f}|{v}|d|", "point", None
    if it in ("slope_2", "slope_4") and v in ("all", "reported_time"):
        h, t = ("H2c", "125") if v == "all" else ("T8", "1000"); return f"{h}|{SET.get(st, st)}|{f}|q{it[-1]}|slope@T={t}|", "point", ("m_orbits",)
    if it == "rho_int":
        h, t = ("H2c", "125") if v == "all" else ("T8", "1000"); return f"{h}|{SET.get(st, st)}|{f}|q4|rho_int@T={t}|", "point", ("m_orbits",)
    if it in ("b_2", "b_4"):
        g, *r = v.split(" "); h, t = ("T8", "1000") if r else ("H2c", "125"); return f"{h}|{SET.get(st, st)}|{f}|q{it[-1]}|{sh(g)}@T={t}|", "median_b", None
    if it == "U": return f"H3a|{part}|{f}||U|", "point", "m"
    if it == "A_min": return f"H3a|{part}|{f}||A_min|", "point", None
    if it == "Q_det": return f"H3b|{st}|{f}||Q|", "point", None
    if it == "pattern": return f"H3c|{st}|{f}|||", "point", "m"
    return None
num = lambda x: isinstance(x, (int, float)) and not isinstance(x, bool)
close = lambda a, b: a == b or abs(a - b) <= 1e-9 * max(abs(a), abs(b), 1e-300)
tot, bad, nokey, zmax = collections.Counter(), [], collections.Counter(), (0, "")
for s in res["statistics"]:
    k = key(s); name = "|".join((s["item"], s["family"], s["set"], s["variant"]))
    if k is None: nokey[s["item"]] += 1; continue
    pre, q, cnt = k; o = orc.get(pre + q); v = s["value"]
    if not num(o) or not num(v):
        tot["undefined on both sides" if not num(o) and v is None else "one side undefined"] += 1
        if num(o) or v is not None: bad.append((name, "value", v, o))
        continue
    tot["values"] += 1
    if not close(v, o): bad.append((name, "value", v, o))
    if cnt is not None:
        c = [orc.get(x if "|" in x else pre + x) for x in ([cnt] if isinstance(cnt, str) else cnt)]
        tot["counts"] += 1
        if None in c or sum(c) != s["n"]: bad.append((name, "count", s["n"], c))
    for e in ("lo", "hi"):
        a, b, se = s[e], orc.get(pre + e), orc.get(pre + "se_" + e)
        if q != "point" or (a is None and not num(b)): continue
        if a is None or not num(b): bad.append((name, e, a, b)); continue
        if isinstance(cnt, str):
            tot["exact ends"] += 1
            if not close(a, b): bad.append((name, e, a, b))
        else:
            tot["bootstrap ends"] += 1
            sd = math.sqrt((se or 0) ** 2 * (1 + 1e4 / B)); dif = abs(a - b)
            z = 0 if close(a, b) else dif / sd if sd > 0 else float("inf")
            if z > zmax[0]: zmax = (z, f"{name} {e} {a} {b} se {sd:.3g}")
            if z > 5: bad.append((name, e + f" z={z:.1f}", a, b))
print("statistics", dict(tot), "| no oracle", dict(nokey), "| largest z %.1f (%s)" % zmax)
V = {"H1a": "H1a", "H1b": "H1b", "H1c": "H1c", "H2a M_W": "H2a|W|{}||M_W|verdict", "H2a M_W/M_S": "H2a|W/S|{}||M_W/M_S|verdict", "H2b": "H2b|{}|F3|||verdict", "H3a U": "H3a|W|{}||U|verdict",
     "H3a A_min": "H3a|W|{}||A_min|verdict", "H3b": "H3b|S|{}||Q|verdict", "H3c": "H3c|R|{}|||verdict", "H2c slope 2": "H2c|R+W+S+U|F3|q2|slope@T=125|verdict", "H2c slope 4": "H2c|R+W+S+U|F3|q4|slope@T=125|verdict",
     "H2c rho_int": "H2c|R+W+S+U|F3|q4|rho_int@T=125|verdict"}
up = lambda x: str(x).replace("_", " ").upper(); nv = 0
for h, d in res["decisions"].items():
    if h == "RP4":
        nv += 2
        for part in "ab":
            o = [(k, v) for k, v in orc.items() if k.startswith("RP4" + part) and k.split("|")[-1] in ("share", "point", "x", "m", "verdict", "pass", "passed", "n") and "orbit" not in k]
            print("RP4" + part, d[part], "| oracle", o)
        continue
    o = orc.get(f"{h}||all|||verdict"); nv += 1
    if up(o) != up(d["verdict"]): bad.append((h, "verdict", d["verdict"], o))
    for r in d["rules"]:
        for f, v in r["families"].items():
            t = V[r["name"]]; ks = [t.format(f)] if "|" in t else [k for k in orc if re.match(rf"{t}\|[^|]*\|{f}\|.*verdict$", k)]
            o = orc.get(ks[0]) if ks else None; nv += 1
            if up(o) != up(v): bad.append((r["name"] + " " + f, "verdict", v, o))
print("verdict lines", nv, "| mismatches", len(bad))
for b in bad[:show]: print("  ", b)
# tables
g12 = lambda x: "%.9e" % x if x else "0"
pool = collections.defaultdict(set)
SRC = {"T2": ["gate", "RP4", "RP4a", "RP4b"], "T3": ["H1a", "H1b"], "T4": ["H1c"], "T6": ["H2a"], "T7": ["H2b"], "T8": ["H2c"], "T10": ["H3a", "H3b"], "T11": ["H3b"], "T12": ["H3c", "RP4a", "RP4"], "T13": ["H4"]}
for k, v in orc.items():
    if num(v) and math.isfinite(v): pool[k.split("|")[0]].add(g12(v))
text = open(out + "/p3-higher-dimensions-2-tables.md", encoding="utf-8").read()
for sec in re.split(r"(?m)^## ", text)[1:]:
    t = sec.split(" ")[0]
    if not re.fullmatch(r"T\d+", t): continue
    ok = set().union(*(pool[s] for s in [t] + SRC.get(t, [])), pool["label"], pool["meta"])
    if t == "T9":                                    # the oracle stores the counts of a budget; the table shows shares
        for k, v in orc.items():
            if k.startswith("T9|") and "|b=" in k and num(v):
                tri = [orc.get(k.rsplit("|", 1)[0] + "|n_" + x, 0) for x in ("regular", "chaotic", "undecided")]
                if sum(tri): ok.add(g12(v / sum(tri)))
    if t == "T14" and len(sys.argv) > 5:             # cost: recomputed here from the manifest
        acc = collections.defaultdict(lambda: [0.0, 0.0])
        for e in json.load(open(sys.argv[5], encoding="utf-8"))["chunks"]:
            for x in e["arms"]: r = acc[x, e["cell"].split(":")[0]]; r[0] += e["thread_seconds"]; r[1] += e["steps"]
        ns = {q: 1e9 * r[0] / r[1] for q, r in acc.items() if r[1]}
        ok |= {g12(x) for r in acc.values() for x in r} | {g12(x) for x in ns.values()}
        ok |= {g12(x / ns["est2_l4b_f", c]) for (b, c), x in ns.items() if b.startswith("cqr") and ns.get(("est2_l4b_f", c))}
    n, miss = 0, []
    for line in sec.split("\n"):
        if not line.startswith("|") or line.startswith("|--"): continue
        for c in line.strip("|").split("|"):
            c = c.strip()
            if re.fullmatch(r"-?\d+\.\d+(e-?\d+)?", c):
                n += 1
                if float(c) != 0 and not {g12(float(c) * (1 + e)) for e in (0, 4e-11, -4e-11)} & ok: miss.append((c, line[:150]))   # 12 printed digits, a tie at the tenth
    print(f"{t}: {n} reals, {len(miss)} without an oracle value")
    for m in (miss if show > 100 else miss[:: max(1, len(miss) // 3)][:3]): print("     ", m)
