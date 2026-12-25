"""Independent oracle of module lyap-kantz (criteria 10 and 12), written from the spec: SciPy k-d tree, no library code.

    python verify/lyap-kantz-oracle.py DIR [DIR_ONE_THREAD]

DIR holds the files of verify/lyap-kantz.jl. With a second folder every file of the two runs is compared byte for byte.
"""
import sys
from functools import lru_cache, partial
from multiprocessing import Pool
from pathlib import Path

import numpy as np
from scipy.spatial import cKDTree

@lru_cache(maxsize=1)
def means(path, k, tau, w, n, radius):
    """E1 and E2: numbers of neighbours, mean separations D[i, a] (NaN without a neighbour), pairs at distance radius."""
    s = np.fromfile(path, "<f8")
    L = len(s) - (k - 1) * tau - n
    y = np.stack([s[m * tau:m * tau + L] for m in range(k)], axis=1)
    a, b = cKDTree(y).query_pairs(radius * (1 + 1e-9), p=np.inf, output_type="ndarray").T
    far = np.abs(b - a) > w
    a, b = a[far], b[far]
    d = np.max(np.abs(y[a] - y[b]), axis=1)
    edge = int(np.sum(np.abs(d - radius) <= 1e-12 * radius))
    a, b = a[d <= radius], b[d <= radius]
    U = np.bincount(a, minlength=L) + np.bincount(b, minlength=L)
    D, last = np.full((n + 1, L), np.nan), (k - 1) * tau
    for i in range(n + 1):
        g = np.abs(s[a + last + i] - s[b + last + i])
        total = np.bincount(a, g, L) + np.bincount(b, g, L)
        np.divide(total, U, out=D[i], where=U > 0)
    return U, D, edge

def check(folder, line):
    name, k, tau, w, n, radius, least, i1, i2, slope, file = line.split()
    k, tau, w, n, least, i1, i2 = map(int, (k, tau, w, n, least, i1, i2))
    U, D, edge = means(folder / f"{name}.f64", k, tau, w, n, float(radius))
    use = U >= least
    head = f"{file:34s} {use.sum():5d} {U.mean():8.2f} {edge:4d}"
    if slope == "error" or not use.any():
        good = slope == "error" and not use.any() and not (folder / f"{file}.bin").exists()
        return good, True, f"{head}  no reference vector in {'both' if good else 'one only: FAIL'}"
    raw = (folder / f"{file}.bin").read_bytes()
    L = len(U)
    if len(raw) != 8 * (L + 2 * (n + 1)):
        return False, False, f"{head}  wrong size: FAIL"
    ints = np.frombuffer(raw, "<i8", L + n + 1)
    lib_U, lib_c, lib_S = ints[:L], ints[L:], np.frombuffer(raw, "<f8", n + 1, 8 * (L + n + 1))
    rows = [row[row > 0] for row in D[:, use]]           # E3
    c, S = np.array([len(r) for r in rows]), np.array([np.mean(np.log(r)) for r in rows])
    dev = np.max(np.abs(S - lib_S))
    fit = np.polyfit(np.arange(i1, i2 + 1), S[i1:i2 + 1], 1)[0]
    dfit = abs(fit - float(slope))
    good = np.array_equal(U, lib_U) and np.array_equal(c, lib_c) and dev <= 1e-10 and dfit <= 1e-10
    return good, False, f"{head} {c.min():5d}  {dev:8.1e} {dfit:8.1e}  {fit:12.8f}  {'ok' if good else 'FAIL'}"

def main(folder, other=None):
    print(f"{'case':34s}  refs  mean |U| edge min c  dev S    dev slope       slope")
    with Pool(4) as pool:   # chunks keep the cases that differ only in the least number of neighbours together
        res = pool.map(partial(check, folder), (folder / "cases.txt").read_text().splitlines(), chunksize=4)
    print(*(r[2] for r in res), sep="\n")
    bad = sum(not r[0] for r in res)
    print(f"criterion 12: {'PASS' if not bad else 'FAIL in ' + str(bad)}, {len(res)} cases, {sum(r[1] for r in res)} without a reference vector in both")
    if other:
        names = sorted(p.name for p in folder.iterdir())
        equal = names == sorted(p.name for p in other.iterdir()) and all((folder / n).read_bytes() == (other / n).read_bytes() for n in names)
        print(f"criterion 10 (two processes, {len(names)} files byte for byte):", "PASS" if equal else "FAIL")
        bad += not equal
    return int(bad > 0)

if __name__ == "__main__":
    sys.exit(main(*map(Path, sys.argv[1:])))
