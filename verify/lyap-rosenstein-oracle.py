"""Independent oracle of module lyap-rosenstein (criteria 10 and 12), written from the spec: SciPy k-d tree, no library code.

    python verify/lyap-rosenstein-oracle.py DIR [DIR_ONE_THREAD]

DIR holds the files of verify/lyap-rosenstein.jl. With a second folder every file of the two runs is compared byte for byte.
"""
import sys
from pathlib import Path

import numpy as np
from scipy.spatial import cKDTree

def curve(y, b, n):
    """E2 and E3: mean log separation and number of nonzero separations at steps 0 to n, for the pairs (a, b[a])."""
    a, S, c = np.arange(len(b)), [], []
    for i in range(n + 1):
        d = np.linalg.norm(y[a + i] - y[b + i], axis=1)
        d = d[d > 0]
        S.append(np.mean(np.log(d)))
        c.append(len(d))
    return np.array(S), np.array(c)

def check(folder, line):
    name, k, w, n, i1, i2, slope = line.split()
    k, w, n, i1, i2 = map(int, (k, w, n, i1, i2))
    s = np.fromfile(folder / f"{name}.f64", "<f8")
    y = np.lib.stride_tricks.sliding_window_view(s, k)   # delay 1
    L = len(y) - n                                       # E1, R1
    dist, idx = cKDTree(y[:L]).query(y[:L], k=2 * w + 2)  # at most 2w + 1 are excluded
    ok = np.abs(idx - np.arange(L)[:, None]) > w
    first = ok.argmax(1)
    d, b = dist[np.arange(L), first], idx[np.arange(L), first]
    lib_S, lib_c, lib_b = (np.fromfile(folder / f"{name}-k{k}-w{w}{end}", t) for end, t in ((".f64", "<f8"), ("-count.i64", "<i8"), ("-index.i64", "<i8")))
    if len(lib_b) != L or len(lib_S) != n + 1 or len(lib_c) != n + 1 or lib_b.min() < 0 or lib_b.max() >= L:
        return False, 0, f"{name:12s} {k} {w}  wrong size or index"
    differ = lib_b != b
    lib_d = np.linalg.norm(y[:L] - y[lib_b], axis=1)
    wrong = int(np.sum((np.abs(lib_b - np.arange(L)) <= w) | (np.abs(lib_d - d) > 1e-12 * d)))
    S, c = curve(y, lib_b if differ.any() else b, n)     # after a near tie: continue with the pairs of the library
    dev = np.max(np.abs(S - lib_S))
    fit = np.polyfit(np.arange(i1, i2 + 1), S[i1:i2 + 1], 1)[0]
    dfit = abs(fit - float(slope))
    good = wrong == 0 and np.array_equal(c, lib_c) and dev <= 1e-10 and dfit <= 1e-10
    return good, int(differ.sum()), f"{name:12s} {k} {w}  {L:5d}  {int(differ.sum()):4d} {wrong:4d}  {c.min():5d}  {dev:8.1e} {dfit:8.1e}  {fit:12.8f}  {'ok' if good else 'FAIL'}"

def main(folder, other=None):
    print("series       k w  pairs  ties wrong min c  dev S    dev slope       slope")
    res = [check(folder, line) for line in (folder / "cases.txt").read_text().splitlines()]
    print(*(r[2] for r in res), sep="\n")
    bad = sum(not r[0] for r in res)
    print(f"criterion 12: {'PASS' if not bad else 'FAIL in ' + str(bad)}, {len(res)} cases, {sum(r[1] for r in res)} near ties")
    if other:
        names = sorted(p.name for p in folder.iterdir())
        equal = names == sorted(p.name for p in other.iterdir()) and all((folder / n).read_bytes() == (other / n).read_bytes() for n in names)
        print(f"criterion 10 (two processes, {len(names)} files byte for byte):", "PASS" if equal else "FAIL")
        bad += not equal
    return int(bad > 0)

if __name__ == "__main__":
    sys.exit(main(*map(Path, sys.argv[1:])))
