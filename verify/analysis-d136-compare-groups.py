"""Group values of T4, T5 and T7 that the first oracle does not store, rebuilt from its orbit values.  python -I analysis-d136-compare-groups.py <tables.md> <oracle json>
T4: median n_agr, share not reached, median n_conv per family, N and cell; T5: median eps_pair; T7: the weighted mean of the two F3 cells equals the family mean (both are arithmetic means)."""
import json, re, sys, statistics as st, collections
T, o = open(sys.argv[1], encoding="utf-8").read(), json.load(open(sys.argv[2]))
lab = collections.defaultdict(dict)
for k, v in o.items():
    p = k.split("|")
    if p[0] == "label": lab[p[1]]["cell"] = p[2]; lab[p[1]][p[-1]] = v
def groups(cell):
    fam = {"y3": "Y3", "y4": "Y4", "f3": "F3"}[cell[:2]]; m = re.search(r"-n(\d+)", cell)
    return {fam, cell, "N=" + (m.group(1) if m else "2")}
def members(g, s): return [i for i, l in lab.items() if g in groups(l["cell"]) and (l["set"] == s or l["part"] == s)]
sec = lambda t: T.split(f"\n## {t} ")[1].split("\n## ")[0].split("\n")
near = lambda a, b: abs(float(a) - b) <= 1e-10 * max(abs(b), 1e-300)
bad, n = [], collections.Counter()
for line in sec("T4"):
    c = [x.strip() for x in line.strip("|").split("|")]
    if len(c) != 6 or not c[2].isdigit() or c[3] == "-": continue
    ids = members(c[0], c[1]); a = [o[f"T4|{i}|orbit|||n_agr"] for i in ids]
    want = (st.median(a), sum(not o[f"T4|{i}|orbit|||n_agr_reached"] for i in ids) / len(ids), st.median([o[f"T4|{i}|orbit|||n_conv"] for i in ids]))
    n["T4"] += 1
    if len(ids) != int(c[2]) or not all(near(x, y) for x, y in zip(c[3:], want)): bad.append((line, len(ids), want))
for line in sec("T5"):
    c = [x.strip() for x in line.strip("|").split("|")]
    if len(c) != 7 or not c[3].isdigit() or c[4] == "-": continue
    ids = members(c[0], c[2]); w = st.median([o[f"T5|{i}|orbit|{c[1]}||eps_pair"] for i in ids]); n["T5"] += 1
    if len(ids) != int(c[3]) or not near(c[4], w): bad.append((line, len(ids), w))
cells = collections.defaultdict(list)
for line in sec("T7"):
    c = [x.strip() for x in line.strip("|").split("|")]
    if len(c) == 5 and c[0].startswith("f3-") and c[3].isdigit() and c[4] != "-": cells[c[1], c[2]].append((int(c[3]), float(c[4])))
for (s, a), v in cells.items():
    w = o.get(f"T7|{s}|F3|{a}|m_a|value")
    if w is None: n["T7 without a family value"] += 1; continue
    n["T7"] += 1
    if not near(sum(k * x for k, x in v) / sum(k for k, _ in v), w): bad.append((s, a, v, w))
print(dict(n), "mismatches", len(bad)); print("\n".join(str(b)[:220] for b in bad[:12]))
