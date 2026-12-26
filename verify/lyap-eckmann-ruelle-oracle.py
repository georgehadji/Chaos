"""Independent evaluation for stage 04 of module lyap-eckmann-ruelle, written from the spec (E1 to E8, A2, A3 of D145).

    python verify/lyap-eckmann-ruelle-oracle.py <dir written by verify/lyap-eckmann-ruelle.jl> [<dir of a run with other threads>]

Criterion 14, by case:
- strict, all fits of full rank and no entry left out: radii, ranks and counts identical, exponents within 1e-6;
- loose, a rank below d or an entry left out (rounding decides there): radii identical, ranks and each count different in at
  most 1 of 1000 references, exponents within 0.01. These limits were set before the first comparison. One entry near the
  zero limit moves an exponent by about 35 / K, which is 0.0035 to 0.007 here.
With a second directory: criterion 12, all files equal byte for byte.

    python verify/lyap-eckmann-ruelle-oracle.py exact <dir>

Second look at the strict cases that fail, listed in exact.txt by the first run, after the library has evaluated them in
double-double (mode exact of verify/lyap-eckmann-ruelle.jl): here in 80-digit decimal arithmetic, by the normal equations
and a Gram-Schmidt recursion. It separates an error of the method from the rounding of binary64.
"""
import sys
from decimal import Decimal, getcontext
from functools import partial
from multiprocessing import Pool
from pathlib import Path

import numpy as np
from scipy.linalg import qr, solve_triangular
from scipy.spatial import cKDTree

EPS = 2.0 ** -52


def balls(s, d, tau, w, q):
    """E1 to E3: radius and neighbours of every reference; a radius of 0 marks too few neighbours."""
    n = len(s) - d * tau
    window = np.lib.stride_tricks.sliding_window_view(s, (d - 1) * tau + 1)[:n]
    tree, refs = cKDTree(window), np.arange(0, n, tau)
    radius, ball = np.zeros(len(refs)), [None] * len(refs)
    todo, k = np.arange(len(refs)), min(n, q + 2 * w + 8)
    while len(todo):
        dist, idx = tree.query(window[refs[todo]], k=k, p=np.inf)
        ok = (np.abs(idx - refs[todo][:, None]) > w) & (dist > 0)
        enough = ok.sum(1) >= q
        r = np.where(enough, np.sort(np.where(ok, dist, np.inf), axis=1)[:, q - 1], 0.0)
        done = (enough & (dist[:, -1] > r)) | (k == n)
        for t in np.flatnonzero(done):
            radius[todo[t]] = r[t]
            ball[todo[t]] = idx[t][ok[t] & (dist[t] <= r[t])]
        todo, k = todo[~done], min(n, 4 * k)
    return refs, radius, ball


def fit(A, y):
    """E4 with A2: coefficients of least norm and the numerical rank."""
    m, d = A.shape
    Q, R, p = qr(A, mode="economic", pivoting=True, check_finite=False)
    pivots = np.abs(np.diag(R))
    r = int(np.sum(pivots > max(m, d) * EPS * pivots[0]))
    alpha = np.zeros(d)
    c = Q.T @ y
    alpha[p] = solve_triangular(R, c, check_finite=False) if r == d else np.linalg.pinv(R[:r]) @ c[:r]
    return alpha, r


def spectrum(s, d, tau, w, q):
    refs, radius, ball = balls(s, d, tau, w, q)
    if not (radius > 0).all():
        return None
    steps = np.arange(d) * tau
    rank, residual, total, count = np.zeros(len(refs), int), np.zeros(len(refs)), np.zeros(d), np.zeros(d, int)
    Q = np.eye(d)
    for t, (a, b) in enumerate(zip(refs, ball)):
        A, y = s[b[:, None] + steps] - s[a + steps], s[b + d * tau] - s[a + d * tau]
        alpha, rank[t] = fit(A, y)
        residual[t] = np.sqrt(np.mean((A @ alpha - y) ** 2))
        T = np.diag(np.ones(d - 1), 1)
        T[-1] = alpha
        Q, R = np.linalg.qr(T @ Q)
        diag = np.diag(R)
        Q = Q * np.where(diag < 0, -1.0, 1.0)
        use = np.abs(diag) > max(len(b), d) * EPS * max(1.0, np.linalg.norm(T))
        total[use] += np.log(np.abs(diag[use]))
        count += use
    return (count, rank, radius, residual, total / (count * tau)) if count.all() else None


def exact_spectrum(s, d, tau, w, q):
    """E4 to E7 in 80 digits for fits of full rank, on the neighbours found above."""
    getcontext().prec = 80
    refs, _, ball = balls(s, d, tau, w, q)
    x, steps = np.array([Decimal(v) for v in s.tolist()], dtype=object), np.arange(d) * tau
    Q, total = [[Decimal(int(i == j)) for j in range(d)] for i in range(d)], [Decimal(0)] * d
    for a, b in zip(refs, ball):
        A, y = x[b[:, None] + steps] - x[a + steps], x[b + d * tau] - x[a + d * tau]
        M = np.column_stack([A.T @ A, A.T @ y])
        for i in range(d):                       # Gauss-Jordan elimination of a positive definite matrix
            M[i] = M[i] / M[i, i]
            for j in range(d):
                if j != i:
                    M[j] = M[j] - M[i] * M[j, i]
        B = Q[1:] + [[sum(M[i, d] * Q[i][j] for i in range(d)) for j in range(d)]]
        columns = []
        for j in range(d):
            v = [B[i][j] for i in range(d)]
            for u in columns:
                c = sum(p * z for p, z in zip(u, v))
                v = [z - c * p for p, z in zip(u, v)]
            size = sum(z * z for z in v).sqrt()
            total[j] += size.ln()
            columns.append([z / size for z in v])
        Q = [[columns[j][i] for j in range(d)] for i in range(d)]
    return np.array([float(v / (len(refs) * tau)) for v in total])


def check_exact(folder, line):
    name, d, tau, w, q, file, _ = line.split()
    d, tau, w, q = int(d), int(tau), int(w), int(q)
    s = np.fromfile(folder / f"{name}.f64", "<f8")
    truth, wide, binary = exact_spectrum(s, d, tau, w, q), np.fromfile(folder / f"{file}.dd", "<f8"), np.fromfile(folder / f"{file}.bin", "<f8")[-d:]
    mine, dev = spectrum(s, d, tau, w, q)[4], lambda v: float(np.max(np.abs(v - truth)))
    first = abs(float(binary[0] - truth[0]))
    return dev(wide) <= 1e-6, f"{file:28s} {dev(wide):8.1e}   {dev(binary):8.1e} {dev(mine):8.1e}   {first:8.1e}", dev(wide), dev(binary), first


def main_exact(folder):
    print("distance to the 80-digit value: library in double-double | library and oracle in binary64 | first exponent, library in binary64")
    with Pool(6) as pool:
        res = pool.map(partial(check_exact, folder), (folder / "exact.txt").read_text().splitlines(), chunksize=1)
    print(*(r[1] for r in res), sep="\n")
    bad = sum(not r[0] for r in res)
    print(f"strict cases in extended precision within 1e-6: {len(res) - bad} of {len(res)}, largest deviations: "
          f"double-double {max(r[2] for r in res):.1e}, binary64 {max(r[3] for r in res):.1e}, first exponent in binary64 {max(r[4] for r in res):.1e}")
    return int(bad > 0)


def check(folder, line):
    name, d, tau, w, q, file, state = line.split()
    d, tau, w, q = int(d), int(tau), int(w), int(q)
    s = np.fromfile(folder / f"{name}.f64", "<f8")
    mine = spectrum(s, d, tau, w, q)
    if state == "error" or mine is None:
        good = state == "error" and mine is None
        return good, "none", f"{file:28s} {'error in both' if good else 'error in one only: FAIL'}"
    n = len(mine[1])
    raw = (folder / f"{file}.bin").read_bytes()
    if len(raw) != 8 * (2 * d + 3 * n):
        return False, "none", f"{file:28s} wrong size: FAIL"
    ints, reals = np.frombuffer(raw, "<i8", d + n), np.frombuffer(raw, "<f8", 2 * n + d, 8 * (d + n))
    count, rank, radius, residual, exponents = ints[:d], ints[d:], reals[:n], reals[n:2 * n], reals[2 * n:]
    strict = (mine[1] == d).all() and (mine[0] == n).all()      # by this program alone, so a wrong count cannot loosen its own test
    dr, dc = int(np.sum(rank != mine[1])), int(np.max(np.abs(count - mine[0])))
    dev, dres = float(np.max(np.abs(exponents - mine[4]))), float(np.max(np.abs(residual - mine[3])) / np.std(s))
    same = np.array_equal(radius, mine[2])
    good = same and (dr == dc == 0 and dev <= 1e-6 if strict else dr <= n / 1000 and dc <= n / 1000 and dev <= 0.01)
    text = f"{file:28s} {'strict' if strict else 'loose ':6s} {'same' if same else 'DIFF'} {int(np.sum(mine[1] < d)):6d} {dr:4d} {int(n - mine[0].min()):6d} {dc:4d}  {dev:8.1e} {dres:8.1e}  {'ok' if good else 'FAIL'}"
    return good, "strict" if strict else "loose", text, dev, abs(float(exponents.max() - mine[4].max()))


def main(folder, other=None):
    print("case                         kind   radii  low rank, differ  left out, differ  dev exponents, dev residual / std")
    with Pool(6) as pool:
        res = pool.map(partial(check, folder), (folder / "cases.txt").read_text().splitlines(), chunksize=2)
    print(*(r[2] for r in res), sep="\n")
    for kind in ("strict", "loose", "none"):
        part = [r for r in res if r[1] == kind]
        worst = f", largest deviation of an exponent {max(r[3] for r in part):.1e}, of the largest exponent {max(r[4] for r in part):.1e}" if part and kind != "none" else ""
        print(f"criterion 14, {kind}: {sum(r[0] for r in part)} of {len(part)} pass{worst}")
    lines = (folder / "cases.txt").read_text().splitlines()
    text = "".join(line + "\n" for line, r in zip(lines, res) if r[1] == "strict" and not r[0])
    bad = sum(not r[0] for r in res)
    print("criterion 14:", "PASS" if not bad else f"FAIL in {bad}", f"({len(res)} cases)")
    if other:
        listing = lambda f: sorted(p.name for p in f.iterdir() if p.suffix != ".dd" and p.name != "exact.txt")     # not of the second look
        names = listing(folder)
        equal = names == listing(other) and all((folder / n).read_bytes() == (other / n).read_bytes() for n in names)
        print(f"criterion 12 (two processes, {len(names)} files byte for byte):", "PASS" if equal else "FAIL")
        bad += not equal
    (folder / "exact.txt").write_text(text)
    return int(bad > 0)


if __name__ == "__main__":
    sys.exit(main_exact(Path(sys.argv[2])) if sys.argv[1] == "exact" else main(*map(Path, sys.argv[1:])))
