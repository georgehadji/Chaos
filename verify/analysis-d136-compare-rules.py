"""O33, second script: point values, counts and exact intervals of the module against analysis-d136-rules.py (rules written again from the text alone).
python -I analysis-d136-compare-rules.py <module out dir> <rules json>"""
import json, sys
R = json.load(open(sys.argv[1] + "/p3-higher-dimensions-2-results.json", encoding="utf-8")); d = json.load(open(sys.argv[2]))
num = lambda x: isinstance(x, (int, float)) and not isinstance(x, bool) and x == x
def key(s):
    i, f, st, v = s["item"], s["family"].lower(), s["set"], s["variant"]
    w = v if v in ("W1", "W2") else "W"
    if i in ("f_a", "f_b"): return f"H1{i[-1]}|{f}|eligible|all|", "value"
    if i == "Q_agr": return f"H1c|{f}|{w}|all|", "Q_agr"
    if i in ("M_W", "M_ratio"): return f"H2a|{f}|{w}|all|", "M_W" if i == "M_W" else "M_W/M_S"
    if i == "sigma_median": return f"H2a|{f}|R|all|", "median_sigma"
    if i == "d": return f"H2b|{f}|{st}|" + ("all|" if v == "all" else f"arm {v}|"), "d"
    if i in ("d0", "E_eff"): return f"H2b|{f}|{st}|all|", {"d0": "d_0"}.get(i, i)
    t = "Tc_reported" if "reported_time" in v else "Tc"; p = "pooled" if st == "all" else st
    if i in ("slope_2", "slope_4"): return f"H2c|{f}|{p}|q{i[-1]}_{t}|", "slope"
    if i in ("b_2", "b_4"): return f"H2c|{f}|{p}|q{i[-1]}_{t}|", "median_b_" + v.split(" ")[0].split(",")[2]
    if i == "rho_int": return f"H2c|{f}|{p}|rho_{t}|", "rho_int"
    if i in ("U", "A_min"): return f"H3a|{f}|{st if st != 'W' else w}|{i}|", "value"
    if i == "Q_det": return f"H3b|{f}|S|all|", "Q_det"
    if i == "pattern": return f"H3c|{f}|R|all|", "value"
n = c = e = und = 0; bad = []; skip = set()
close = lambda a, b: abs(a - b) <= 1e-9 * max(abs(a), abs(b), 1e-300)
for s in R["statistics"]:
    k = key(s)
    if k is None: skip.add(s["item"]); continue
    v, o = s["value"], d.get(k[0] + k[1])
    if v is None or not num(o):
        und += 1
        if v is not None or num(o): bad.append((k, v, o))
        continue
    n += 1
    if not close(v, o): bad.append((k, v, o))
    m = d.get(k[0] + "m")
    if m is not None:
        c += 1; m2 = m + (d.get(k[0] + "m_S", 0) if s["set"] == "W/S" else 0)
        if s["n"] != m2: bad.append((k, "n", s["n"], m2))
    for q in ("lo", "hi"):
        o = d.get(k[0] + q)
        if num(o):
            e += 1
            if not close(o, s[q]): bad.append((k, q, s[q], o))
for part, st in (("a", "R"), ("b", "C")):
    p = {q: d.get(f"RP4{part}|y3+y4-n2-w|{st}|all|{q}") for q in ("x", "m", "no_fit", "verdict")}
    print("RP4" + part, "module", R["decisions"]["RP4"][part], "| rules", p)
print(f"values {n}, counts {c}, exact ends {e}, undefined on both sides {und}, no counterpart {sorted(skip)}, mismatches {len(bad)}")
for b in bad[:40]: print("  ", b)
