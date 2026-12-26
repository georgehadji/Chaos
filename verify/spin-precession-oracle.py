"""Criterion 17 of spin-precession: a second code on the same La2010a file.

python verify/spin-precession-oracle.py <La2010a_alkhqp3L.dat> <spin-precession-oracle-input.txt> [step in years]

Own reading of the file, SciPy spline, classical Runge-Kutta. The step divides the knot spacing, because the third derivative of the spline
jumps at a knot; an adaptive DOP853 with steps across the knots is less accurate here (D151).
"""
import sys

import numpy as np
from scipy.interpolate import CubicSpline

table = np.loadtxt(sys.argv[1], max_rows=18011)[::-1]
rows = [r.split() for r in open(sys.argv[2])]
v = np.array([[float(x) for x in r[1:]] for r in rows])
# constants of LaskarJoutelRobutel1993 Box 1, typed here again and compared with those of the library
ARCSEC = np.pi / 648000
moon = np.array([r[0] == "moon" for r in rows])
ratio = np.array([1.0 if r[0] == "moon" else float(r[0]) for r in rows])
c1, c2, c3 = (np.where(moon, c, 0.0) * ARCSEC for c in (37.526603, -0.001565, 0.000083))
c4, pg = 34.818618 * ratio * ARCSEC, np.full(len(rows), 0.019188 * ARCSEC)
assert np.allclose(np.array([c1, c2, c3, c4, pg]).T, v[:, :5], rtol=1e-14, atol=0)
s = v[:, 5:8].T.copy()
h = -float(sys.argv[3]) if len(sys.argv) > 3 else -100.0
steps = round(18e6 / -h)

k, e, q, p = CubicSpline(table[:, 0] * 1000.0, table[:, 3:7])(np.arange(2 * steps + 1) * h / 2).T
inc, node = 2 * np.arcsin(np.hypot(p, q)), np.arctan2(p, q)
normal = np.array([np.sin(inc) * np.sin(node), -np.sin(inc) * np.cos(node), np.cos(inc)]).T
s0 = 0.5 * (1 - k * k - e * e) ** -1.5 - 0.522e-6


def rhs(j, s):
    n = normal[j]
    x = n @ s
    rate = (c1 + c4 * s0[j]) * x + c2 * (2 * x * x - 1) / np.sqrt(1 - x * x) + c3 * (6 * x * x - 1) - pg
    return -rate * np.array([n[1] * s[2] - n[2] * s[1], n[2] * s[0] - n[0] * s[2], n[0] * s[1] - n[1] * s[0]])


for i in range(steps):
    a = rhs(2 * i, s)
    b = rhs(2 * i + 1, s + h / 2 * a)
    c = rhs(2 * i + 1, s + h / 2 * b)
    d = rhs(2 * i + 2, s + h * c)
    s = s + h / 6 * (a + 2 * b + 2 * c + d)

for r, err in zip(rows, np.degrees(np.linalg.norm(s - v[:, 8:11].T, axis=0))):
    print(f"{r[0]:5s} axis difference after 18 Myr: {err:.1e} deg")
