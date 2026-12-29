"""Second code for module shadow-hamiltonian (oracle O7 of the spec, criteria 1, 3, 11). Written from the equations, shares nothing with the Julia code: the nested
Poisson brackets are symbolic (SymPy), the logarithm of the product is taken in words over exact or 60-digit numbers, and every word is evaluated as its own bracket,
without the nine functions and without the action table.

    python verify/shadow-hamiltonian-oracle.py CASES     CASES: written by verify/shadow-hamiltonian.jl, one record per line (see `compare`)

Prints:  AC<n> | quantity | value | bound | PASS/FAIL/INFO
"""
import itertools
import sys
from fractions import Fraction

import mpmath as mp
import sympy as sp

mp.mp.dps = 60
FAILED = 0


def emit(ac, what, value, bound, ok):
    global FAILED
    FAILED += ok is False
    print(" | ".join((ac, what, str(value), str(bound), "INFO" if ok is None else "PASS" if ok else "FAIL")), flush=True)


def bracket(a, b, xs, ys):
    """{A, B} = A_y . B_x - A_x . B_y (Equation 1)."""
    return sum(sp.diff(a, y) * sp.diff(b, x) - sp.diff(a, x) * sp.diff(b, y) for x, y in zip(xs, ys))


def words(n):
    return ["".join(w) for w in itertools.product("KV", repeat=n)]


def nested(K, V, xs, ys):
    """word -> right-nested bracket {l1, {l2, ... {l(n-1), ln}}}, words of 2 to 5 letters."""
    r = {"K": K, "V": V}
    for n in range(2, 6):
        for w in words(n):
            inner = r[w[1:]]
            r[w] = sp.Integer(0) if inner == 0 else sp.expand(bracket(r[w[0]], inner, xs, ys))
    return r


# series in words: dict word -> coefficient, at most 5 letters
def mul(a, b):
    r = {}
    for u, x in a.items():
        for v, y in b.items():
            if len(u) + len(v) <= 5:
                r[u + v] = r.get(u + v, 0) + x * y
    return r


def exp(a, one):
    r, t = {"": one}, {"": one}
    for n in range(1, 6):
        t = {w: x / n for w, x in mul(t, a).items()}
        for w, x in t.items():
            r[w] = r.get(w, 0) + x
    return r


def log(p, one):
    a = {w: x for w, x in p.items() if w}
    r, t = {}, {"": one}
    for n in range(1, 6):
        t = mul(t, a)
        for w, x in t.items():
            r[w] = r.get(w, 0) + (x if n % 2 else -x) / n
    return r


def series(c, d, kappa, one):
    """Logarithm of one step, first drift first; kappa: a kick with the potential kappa h^3 W on both sides, W = {V, {V, K}}."""
    corr = exp({"VVK": kappa, "VKV": -2 * kappa, "KVV": kappa}, one)
    p = corr
    for a, b in zip(c, d):
        p = mul(mul(p, exp({"K": a}, one)), exp({"V": b}, one))
    return log(mul(p, corr), one)


def identities():
    q, phi, p, act, om, e = sp.symbols("q phi p I omega eps", real=True)
    xs, ys = (q, phi), (p, act)
    K, V = p**2 / 2 + om * act, -sp.cos(q) * (1 - e * sp.cos(phi))
    v, a = (p, om), (sp.diff(V, q), sp.Integer(0))

    def D(f, *us):
        for u in us:
            f = sum(ui * sp.diff(f, x) for ui, x in zip(u, xs))
        return f

    # the directions are constants for D, so they are symbols first
    vs, as_ = sp.symbols("v1 v2"), (sp.Symbol("a1"), sp.Integer(0))
    put = {vs[0]: v[0], vs[1]: v[1], as_[0]: a[0]}
    ev = lambda *us: D(V, *us).subs(put)
    hv = D(sp.diff(V, q), vs).subs(put)
    F = {"K": K, "V": V, "N1": ev(vs), "B1": ev(vs, vs), "W": ev(as_), "C1": ev(vs, vs, vs), "C2": ev(vs, as_), "E1": ev(vs, vs, vs, vs), "E2": ev(vs, vs, as_),
         "E3": hv**2, "E4": ev(as_, as_)}
    L = lambda A, f: bracket(A, F[f], xs, ys)
    zero = lambda x: sp.simplify(sp.expand(x)) == 0
    table = {"K": (0, -F["N1"]), "V": (F["N1"], 0), "N1": (F["B1"], -F["W"]), "B1": (F["C1"], -2 * F["C2"]), "W": (2 * F["C2"], 0), "C1": (F["E1"], -3 * F["E2"]),
             "C2": (F["E2"] + F["E3"], -F["E4"])}
    bad = [f for f, (k, w) in table.items() if not (zero(L(K, f) - k) and zero(L(V, f) - w))]
    emit("AC3", "Equation 5 on F7, symbolic: rows that are not identities", bad, "[]", not bad)
    H = K + V
    six = {"N1": L(H, "V") - F["N1"], "B1-W": L(H, "N1") - F["B1"] + F["W"], "C1-2C2": L(H, "B1") - F["C1"] + 2 * F["C2"], "2C2": L(H, "W") - 2 * F["C2"],
           "E1-3E2": L(H, "C1") - F["E1"] + 3 * F["E2"], "E2+E3-E4": L(H, "C2") - F["E2"] - F["E3"] + F["E4"]}
    bad = [k for k, x in six.items() if not zero(x)]
    emit("AC11", "Equation 9 on F7, symbolic: identities that fail", bad, "[]", not bad)
    emit("AC11", "Equation 10: W = sin(q)^2 (1 - eps cos(phi))^2", zero(F["W"] - (sp.sin(q) * (1 - e * sp.cos(phi)))**2), True, zero(F["W"] - (sp.sin(q) * (1 - e * sp.cos(phi)))**2))
    # order 4: h^4 H_4 minus (g2 E2 + g3 E3) is {H, x C1 + y C2} for every H_4
    e1, e2, e3, e4 = sp.symbols("e1:5")
    rest = e1 * F["E1"] + e2 * F["E2"] + e3 * F["E3"] + e4 * F["E4"] - (3 * e1 + e2 + e4) * F["E2"] - (e3 + e4) * F["E3"] - e1 * L(H, "C1") + e4 * L(H, "C2")
    emit("AC11", "Equation 9, order 4: the remainder is a total derivative for any e1 to e4", zero(rest), True, zero(rest))
    b1, w1 = sp.symbols("b w")
    rest = b1 * F["B1"] + w1 * F["W"] - (b1 + w1) * F["W"] - b1 * L(H, "N1")
    emit("AC11", "Equation 9, order 2: the remainder is a total derivative for any b and w", zero(rest), True, zero(rest))
    # Equation 7: the rows, as sums of brackets on F7 with exact fractions
    h = Fraction(1, 2)
    N = nested(K, V, xs, ys)
    rows = {"drift, kick, drift": ([h, h], [Fraction(1), Fraction(0)], (-24, 12, (7, 5760), -80, -240, 60)),
            "kick, drift, kick": ([Fraction(0), Fraction(1), Fraction(0)], [h, h, Fraction(0)], (12, -24, (-1, 720), 120, 60, -240))}
    for name, (c, d, r) in rows.items():
        r = [sp.Rational(*x) if isinstance(x, tuple) else sp.Rational(1, x) for x in r]
        want = {2: r[0] * F["B1"] + r[1] * F["W"], 3: 0, 4: 0, 5: r[2] * F["E1"] + r[3] * F["E2"] + r[4] * F["E3"] + r[5] * F["E4"]}
        want = {2: 0, 3: want[2], 4: 0, 5: want[5]}
        s = series(c, d, Fraction(0), Fraction(1))
        ok = all(zero(sum(sp.Rational(x.numerator, x.denominator) / n * N[w] for w, x in s.items() if len(w) == n) - want[n]) for n in want)
        emit("AC1", f"Equation 7, {name}: sums of brackets with exact fractions equal the row", ok, True, ok)
    return N, (q, phi, p, act, om, e)


def compare(path, N7, sym7):
    """M name digits kappa c... ; d...   sets the method;  P flow h params... ; z... ; H1 H2 H3 H4 (each h^n H_n from the library, 256 bits)."""
    q1, p1, a = sp.symbols("q p a", real=True)
    x, y, w1, w2 = sp.symbols("x1:3"), sp.symbols("y1:3"), sp.Symbol("w1"), sp.Symbol("w2")
    flows = {"F7": (N7, (*sym7[4:], *sym7[:4])), "F4": (nested(p1**2 / 2, -a * sp.cos(q1), (q1,), (p1,)), (a, q1, p1)),
             "HO": (nested((y[0]**2 + y[1]**2) / 2, (w1**2 * x[0]**2 + w2**2 * x[1]**2) / 2, x, y), (w1, w2, *x, *y))}
    order = [w for n in range(2, 6) for w in words(n)]
    fun = {k: sp.lambdify(s, [N[w] for w in order], "mpmath", cse=True) for k, (N, s) in flows.items()}
    worst, count, s = {}, 0, None
    for line in open(path):
        f = line.split()
        if f[0] == "M":
            i = f.index(";")
            name, kappa, c, d = f[1], mp.mpf(f[2]), [mp.mpf(t) for t in f[3:i]], [mp.mpf(t) for t in f[i + 1:]]
            s = series(c, d, kappa, mp.mpf(1))
            continue
        i = f.index(";")
        flow, h, args, lib = f[1], mp.mpf(f[2]), [mp.mpf(t) for t in f[3:i]], [mp.mpf(t) for t in f[i + 1:]]
        B = dict(zip(order, fun[flow](*args)))
        for n in range(2, 6):
            own = h**(n - 1) * sum(s.get(w, 0) / n * B[w] for w in words(n))
            worst[flow] = max(worst.get(flow, mp.mpf(0)), abs(own - lib[n - 2]))
        count += 1
    for flow, x in worst.items():
        emit("AC3", f"{flow}: h H_1 to h^4 H_4 of the library against the brackets, largest difference ({count} method-state pairs in all flows)", mp.nstr(x, 3), "1e-45", x <= mp.mpf("1e-45"))


if __name__ == "__main__":
    print(f"# shadow-hamiltonian oracle, sympy {sp.__version__}, mpmath {mp.__version__}, {mp.mp.dps} digits")
    compare(sys.argv[1], *identities())
    print(f"# SUMMARY ORACLE FAIL={FAILED}")
    sys.exit(FAILED > 0)
