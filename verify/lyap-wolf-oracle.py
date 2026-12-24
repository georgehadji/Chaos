"""Independent oracle of module lyap-wolf (criteria 10, 12, 13), written from the spec: NumPy, no library code.

    python verify/lyap-wolf-oracle.py DIR [--threads DIR2] [--fortran EXE]

DIR holds the files of verify/lyap-wolf.jl. Every step is recomputed from the pair the library had before it, so a
near tie does not end the comparison. --threads compares two runs byte for byte. --fortran runs the program of the
source (Wolf1985, Appendix B, in 64-bit reals; it is copyrighted and not in the repository) on the same series; it reads
"N k tau dt d_max d_min E" from standard input, the series from a file INPUT., and prints i, j, d, d', exponent per step.
"""
import argparse
import os
import subprocess
import sys
import tempfile
from collections import Counter
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np

THETA, ANGLE_TIE, LIMIT_TIE = 0.3, 1e-7, 1e-10
KINDS = ("first", "direct", "relaxed", "kept")


def angles(u, v):
    """Angle between the lines along u (rows) and v. Kahan's form, accurate near 0, unlike arccos."""
    if u.shape[1] == 1:
        return np.zeros(len(u))
    a, b = u / np.linalg.norm(u, axis=1)[:, None], v / np.linalg.norm(v)
    p, q = np.linalg.norm(a - b, axis=1), np.linalg.norm(a + b, axis=1)
    return 2 * np.arctan2(np.minimum(p, q), np.maximum(p, q))


def candidates(y, i, old, L, w, dmin):
    """Admissible partners of vector i, their distances and angles to the evolved separation from vector old."""
    u = y[i] - y[:L]
    d = np.linalg.norm(u, axis=1)
    m = np.flatnonzero((np.abs(np.arange(L) - i) > w) & (d >= dmin) & (d > 0))
    return m, d[m], angles(u[m], y[i] - y[old])


def choose(m, d, th, dmax):
    """A4 and A6 literally. Returns partner (or None), kind, and whether a value lies near a limit it was compared with."""
    near, a = False, THETA
    while a < np.pi:
        for z in range(1, 6):
            near |= bool(np.any(np.abs(d / (z * dmax) - 1) < LIMIT_TIE))
            q = np.flatnonzero(d <= z * dmax)
            if len(q):
                best = q[np.lexsort((m[q], d[q], th[q]))[0]]
                near |= abs(th[best] / a - 1) < LIMIT_TIE
                if th[best] < a:
                    return best, "direct" if a == THETA and z == 1 else "relaxed", near, z * dmax
        a *= 2
    return None, "kept", near, 5 * dmax


def excused(j, best, near, limit, m, d, th):
    """Criterion 12: a difference is allowed for two angles within 1e-7 rad or a value at its limit."""
    at = np.flatnonzero(m == j)
    tie = best is not None and len(at) == 1 and at[0] != best and d[at[0]] <= limit * (1 + LIMIT_TIE) and abs(th[at[0]] - th[best]) <= ANGLE_TIE
    return tie or near


def load(folder, row):
    name, k, E, w, cut, M, early, lam, dmin, dmax = row.split()
    k, E, w, cut, M = map(int, (k, E, w, cut, M))
    s = np.fromfile(folder / f"{name}.f64", "<f8")
    r = np.fromfile(folder / f"{name}-k{k}-E{E}-w{w}-c{cut}.f64", "<f8").reshape(5, M)
    s = s[:len(s) - cut]
    y = np.stack([s[n:len(s) - (k - 1) + n] for n in range(k)], 1)
    return name, k, E, w, y, len(y) - E, r[0].astype(int), r[1].astype(int), r[2], r[3], r[4].astype(int), early == "true", float(lam), float(dmin), float(dmax)


def check(args):
    folder, row = args
    name, k, E, w, y, L, i, j, d, g, kind, early, lam, dmin, dmax = load(folder, row)
    ties, bad, dev = 0, [], 0.0
    first = np.linalg.norm(y[0] - y[:L], axis=1)
    first[(np.arange(L) <= w) | (first < dmin) | (first == 0)] = np.inf
    if j[0] != first.argmin() or i[0] != 0 or kind[0] != 0:
        bad.append(0)
    for n in range(len(i)):
        f = np.linalg.norm(y[i[n] + E] - y[j[n] + E])
        d0 = np.linalg.norm(y[i[n]] - y[j[n]])
        dev = max(dev, abs(np.log(f / d0) - g[n]), abs(d[n] / d0 - 1))
        nxt = i[n] + E
        if nxt >= L:
            if n != len(i) - 1 or early:
                bad.append(n)
            break
        m, dc, th = candidates(y, nxt, j[n] + E, L, w, dmin)
        best, what, near, limit = choose(m, dc, th, dmax)
        want = j[n] + E if best is None else m[best]
        if n == len(i) - 1:  # the run ended here: only right for a kept pair past the usable range
            if not (early and want >= L and what == "kept"):
                bad.append(n)
        elif (i[n + 1], j[n + 1], KINDS[kind[n + 1]]) != (nxt, want, what):
            if i[n + 1] == nxt and excused(j[n + 1], best, near, limit, m, dc, th):
                ties += 1
            else:
                bad.append(n + 1)
    dev_lam = abs(lam - np.sum(g) / (len(g) * E))
    ok = not bad and dev <= 1e-10 and dev_lam <= 1e-12
    c = np.bincount(kind, minlength=4)
    return ok, len(i), ties, f"{name:12s} {k} {E} {w}  {len(i):6d} {c[1]:6d} {c[2]:6d} {c[3]:6d}  {str(early):5s} {ties:5d} {len(bad):5d}  {dev:8.1e}  {lam:9.6f}  {'ok' if ok else 'FAIL at ' + str(bad[:3])}"


def fortran(args):
    folder, row, exe = args
    name, k, E, w, y, L, i, j, d, g, kind, early, lam, dmin, dmax = load(folder, row)
    s = np.fromfile(folder / f"{name}.f64", "<f8")
    with tempfile.TemporaryDirectory() as tmp:
        Path(tmp, "INPUT.").write_text("\n".join(f"{x:.17g}" for x in s) + "\n")
        out = subprocess.run([exe], input=f"{len(s)} {k} 1 1.0 {dmax:.17g} {dmin:.17g} {E}\n", cwd=tmp, capture_output=True, text=True).stdout
    F = np.array([[float(x) for x in l.split()] for l in out.splitlines() if l.strip()])
    n = min(len(F), len(i))
    differ = np.flatnonzero((F[:n, 0] - 1 != i[:n]) | (F[:n, 1] - 1 != j[:n]))
    same = int(differ[0]) if len(differ) else n
    dev = float(np.max(np.abs(np.log(F[:same, 3] / F[:same, 2]) - g[:same]), initial=0))
    # the source stops at IND >= NPT, one usable vector earlier than A3; a kept pair past the end stops only the library
    whole = same == len(i) or (same == len(F) == len(i) - 1 and i[-1] == L - 1)
    why = "early end" if whole and early else "all steps" if whole else "DIFFERENT"
    if not whole and same:
        m, dc, th = candidates(y, i[same], j[same - 1] + E, L, w, dmin)
        best, _, near, limit = choose(m, dc, th, dmax)
        chosen = {int(j[same]), int(F[same, 1]) - 1} - ({int(m[best])} if best is not None else set())
        if all(excused(p, best, near, limit, m, dc, th) for p in chosen):
            why = "near tie"
    ok = why != "DIFFERENT" and dev <= 1e-10
    return ok, why, f"{name:12s} {k} {E}  {len(i):6d} {len(F):6d} {same:6d}  {dev:8.1e}  {F[-1, 4] * np.log(2):9.6f} {lam:9.6f}  {why}  {'ok' if ok else 'FAIL'}"


def main():
    p = argparse.ArgumentParser()
    p.add_argument("dir", type=Path)
    p.add_argument("--threads", type=Path)
    p.add_argument("--fortran")
    a = p.parse_args()
    rows = (a.dir / "cases.txt").read_text().splitlines()
    whole, cut = ([r for r in rows if (r.split()[4] == "0") == c] for c in (True, False))
    fail = 0
    with ProcessPoolExecutor(min(8, os.cpu_count())) as pool:
        print("criterion 12\nseries       k E w   steps direct relaxed kept  early  ties wrong  max dev   exponent")
        res = list(pool.map(check, [(a.dir, r) for r in whole]))
        print(*(r[3] for r in res), sep="\n")
        wrong = sum(not r[0] for r in res)
        fail += wrong
        print(f"criterion 12: {'PASS' if not wrong else 'FAIL in ' + str(wrong)}, {len(res)} cases, {sum(r[1] for r in res)} steps, {sum(r[2] for r in res)} near ties")
        if a.fortran:
            print("criterion 13\nseries       k E  library source  equal  max dev  source    library")
            res = list(pool.map(fortran, [(a.dir, r, os.path.abspath(a.fortran)) for r in cut]))
            print(*(r[2] for r in res), sep="\n")
            wrong = sum(not r[0] for r in res)
            fail += wrong
            print(f"criterion 13: {'PASS' if not wrong else 'FAIL in ' + str(wrong)}, {dict(Counter(r[1] for r in res))}")
    if a.threads:
        names = sorted(q.name for q in a.dir.iterdir())
        equal = names == sorted(q.name for q in a.threads.iterdir()) and all((a.dir / n).read_bytes() == (a.threads / n).read_bytes() for n in names)
        fail += not equal
        print(f"criterion 10 (two processes, {len(names)} files byte for byte):", "PASS" if equal else "FAIL")
    return int(fail > 0)


if __name__ == "__main__":
    sys.exit(main())
