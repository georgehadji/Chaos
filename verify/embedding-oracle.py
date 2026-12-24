"""Independent oracle of module embedding (criteria 10 and 12), written from the spec: SciPy k-d tree, no library code.

    python verify/embedding-oracle.py DIR [DIR_ONE_THREAD]

DIR holds the files of verify/embedding.jl. With a second folder every file of the two runs is compared byte for byte.
"""
import sys
from pathlib import Path

import numpy as np
from scipy.spatial import cKDTree

R_TOL, A_TOL = 15.0, 2.0


def neighbours(y, w):
    """Distance to the nearest vector with |i - j| > w, its index, and whether that minimum is unique."""
    m = len(y)
    dist, idx = cKDTree(y).query(y, k=min(2 * w + 3, m))  # at most 2w + 1 are excluded: two admissible ones remain
    ok = np.abs(idx - np.arange(m)[:, None]) > w
    rows, first = np.arange(m), ok.argmax(1)
    ok[rows, first] = False
    second = np.where(ok.any(1), dist[rows, ok.argmax(1)], np.inf)
    d = dist[rows, first]
    return d, idx[rows, first], second > d * (1 + 1e-12)


def main(folder, other=None):
    bad = 0
    print("series       w  k      n     max rel d   index differs   F oracle   F library   flags near threshold")
    for line in (folder / "shares.txt").read_text().splitlines():
        name, w, k, n, share, ratio, size = line.split()
        w, k, n = int(w), int(k), int(n)
        s = np.fromfile(folder / f"{name}.f64", "<f8")
        y = np.stack([s[m:m + n] for m in range(k)], 1)
        d, j, unique = neighbours(y, w)
        lib_d = np.fromfile(folder / f"{name}-w{w}-k{k}.f64", "<f8")
        lib_j = np.fromfile(folder / f"{name}-w{w}-k{k}.i64", "<i8")
        rel = np.max(np.abs(lib_d - d) / np.where(d > 0, d, 1))
        wrong = int(np.sum((lib_j != j) & unique))
        gap = np.abs(s[k:k + n] - s[j + k])
        with np.errstate(divide="ignore", invalid="ignore"):
            q1 = np.where(gap == 0, 0, gap / d)
        q2 = gap / np.sqrt(np.mean((s - s.mean()) ** 2))
        f = [np.count_nonzero(b) / n for b in ((q1 > R_TOL) | (q2 > A_TOL), q1 > R_TOL, q2 > A_TOL)]
        near = int(np.sum((np.abs(q1 / R_TOL - 1) < 1e-10) | (np.abs(q2 / A_TOL - 1) < 1e-10)))
        same = f == [float(share), float(ratio), float(size)]
        fail = len(lib_d) != n or rel > 1e-12 or wrong > 0 or not (same or near)
        bad += fail
        print(f"{name:12s} {w:2d} {k:2d} {n:6d}   {rel:9.2e}   {wrong:6d}          {f[0]:.6f}   {float(share):.6f}   {near}   {'FAIL' if fail else 'ok'}")
    print("criterion 12:", "PASS" if bad == 0 else f"FAIL in {bad} rows")
    if other:
        names = sorted(p.name for p in folder.iterdir())
        equal = names == sorted(p.name for p in other.iterdir()) and all((folder / n).read_bytes() == (other / n).read_bytes() for n in names)
        print(f"criterion 10 (two processes, {len(names)} files byte for byte):", "PASS" if equal else "FAIL")
        bad += not equal
    return int(bad > 0)


if __name__ == "__main__":
    sys.exit(main(*map(Path, sys.argv[1:])))
