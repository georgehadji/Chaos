"""Plot of D126d: realized finite-time constants against N with the defaults pairing_const = 37 and control_const = 56.
    python -I verify/experiments-d125-plot.py d126d.csv out.png
CSV columns: kind (pair or ctl), cell, N, starts, worst_C, worst_ratio, bound_const (written by verify/experiments-d125-calib.jl)."""
import csv, math, sys, collections
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

rows = list(csv.DictReader(open(sys.argv[1])))
by = collections.defaultdict(dict)
for r in rows:
    by[(r["kind"], r["cell"])][int(r["N"])] = (float(r["worst_C"]), float(r["worst_ratio"]), int(r["starts"]))
fig, ax = plt.subplots(1, 3, figsize=(17, 5.2))
cm = plt.get_cmap("tab20")
for i, ((k, c), v) in enumerate(sorted(by.items())):
    if k != "pair":
        continue
    ns = sorted(v)
    ax[0].plot(ns, [v[n][0] for n in ns], "o-", ms=3, lw=1, color=cm(i % 20), label=c)
ax[0].axhline(37, color="k", ls="--", lw=1.2); ax[0].text(1100, 39, "pairing_const = 37", fontsize=8)
ax[0].set_xscale("log", base=2); ax[0].set_yscale("log"); ax[0].set_ylim(0.5, 60)
ax[0].set_xlabel("N (handoffs)"); ax[0].set_ylabel("worst C_pair = max_i |lambda_i + lambda_(d+1-i)| N")
ax[0].set_title("Pairing, 12 study cells (%d starts each)" % list(by[("pair", "Y3-a")].values())[0][2], fontsize=10); ax[0].legend(fontsize=6, ncol=2, loc="lower right")
j = 0
for (k, c), v in sorted(by.items()):
    if k != "ctl":
        continue
    ns = sorted(v)
    ax[1].plot(ns, [v[n][0] for n in ns], "s-", ms=3, lw=1, color=cm(2 * j % 20), label=c); j += 1
k0 = by[("ctl", "chain-N3-K0-L5")]; ns = sorted(k0)
x = [math.log(n) for n in ns]; y = [k0[n][0] for n in ns]; m = len(x)
sl = (sum((a - sum(x) / m) * (b - sum(y) / m) for a, b in zip(x, y))) / sum((a - sum(x) / m) ** 2 for a in x)
ax[1].axhline(56, color="k", ls="--", lw=1.2); ax[1].text(1100, 59, "control_const = 56", fontsize=8)
ax[1].set_xscale("log", base=2); ax[1].set_yscale("log"); ax[1].set_ylim(0.5, 90)
ax[1].set_xlabel("N (handoffs)"); ax[1].set_ylabel("worst C_ctl = max_i |lambda_i - exact_i| N")
ax[1].set_title("Controls (frames: %d); zero exponent: C grows %.2f per ln N" % (list(k0.values())[0][2], sl), fontsize=10); ax[1].legend(fontsize=6, loc="lower right")
for (k, c), v in sorted(by.items()):
    ns = sorted(v)
    ax[2].plot(ns, [v[n][1] for n in ns], "o-" if k == "pair" else "s--", ms=3, lw=1, color=cm((hash(c) % 20)), label=None)
ax[2].axhline(1, color="r", lw=1.2); ax[2].text(1100, 1.05, "ratio 1 = bound", fontsize=8, color="r")
ax[2].set_xscale("log", base=2); ax[2].set_yscale("log"); ax[2].set_ylim(0.005, 2)
ax[2].set_xlabel("N (handoffs)"); ax[2].set_ylabel("worst ratio, realized error / bound (D126 items 1 and 2)")
ax[2].set_title("Ratio to the bound (circles pairing, squares controls)", fontsize=10)
fig.suptitle("D126d: realized finite-time constants on verify-only starts, N up to N_1 = 2^20 (K24 repeat)", fontsize=11)
fig.tight_layout(); fig.savefig(sys.argv[2], dpi=130)
print("slope of C against ln N for the zero exponent:", round(sl, 3))
