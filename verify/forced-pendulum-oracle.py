# Second code (oracle O4) of module forced-pendulum: SciPy with its own right-hand side, written from the spec equations only.
#   python verify/forced-pendulum-oracle.py          prints "key values..." lines, read by verify/forced-pendulum.jl
# Equations: workspaces/module-build/stages/01-spec/output/forced-pendulum-spec.md (2, 11, 13, 14 and criterion 17).
import numpy as np
import scipy
from scipy.integrate import quad, solve_ivp
from scipy.special import ellipk

TOL = dict(method="DOP853", rtol=1e-13, atol=1e-14)


def rhs(t, z, omega, eps, phi0):  # (q, p, I), phase phi0 + omega t
    q, p, _ = z
    phi = phi0 + omega * t
    return [p, -np.sin(q) * (1 - eps * np.cos(phi)), eps * np.cos(q) * np.sin(phi)]


def rhs_var(t, z, omega, eps, phi0):  # (q, p) and the 2 x 2 Jacobian, row by row
    q, p, a, b, c, d = z
    s = 1 - eps * np.cos(phi0 + omega * t)
    k = -np.cos(q) * s
    return [p, -np.sin(q) * s, c, d, k * a, k * b]


def show(key, values):
    print(key, *(f"{float(v):.17g}" for v in values))


print("version", scipy.__version__)
OMEGA, EPS, PHI0 = 3.0, 0.2, 0.3
T = 2 * np.pi / OMEGA

# Criterion 17: end states of three regular orbits after 100 periods; q is not reduced.
for name, q, p in (("orbit1", 0.5, 0.3), ("orbit2", 1.0, -0.7), ("orbit3", 0.2, 3.5)):
    sol = solve_ivp(rhs, (0, 100 * T), [q, p, 0.0], args=(OMEGA, EPS, PHI0), **TOL)
    show(name, sol.y[:, -1])

# Jacobian of one period from the variational equations: a regular and a chaotic start.
for name, q, p in (("jac1", 0.5, 0.3), ("jac2", 3.1, 0.0)):
    sol = solve_ivp(rhs_var, (0, T), [q, p, 1, 0, 0, 1], args=(OMEGA, EPS, PHI0), **TOL)
    show(name, sol.y[2:, -1])

# Growth rate of the saddle orbit from the trace over one period.
for i, (omega, eps) in enumerate(((3.0, 0.2), (5.0, 0.5), (2.0, 0.2)), 1):
    sol = solve_ivp(rhs_var, (0, 2 * np.pi / omega), [np.pi, 0, 1, 0, 0, 1], args=(omega, eps, 0.0), **TOL)
    show(f"rate{i}", [np.arccosh((sol.y[2, -1] + sol.y[5, -1]) / 2) * omega / (2 * np.pi)])

# Integral of Equation 13 at phi0 = pi/2, divided by eps: p sin q cos(omega t + phi0) on p = 2 sech t, sin q = 2 tanh t sech t.
# At phi0 = 0 it vanishes because the integrand is odd, so this value fixes amplitude and sign (-A sin phi0).
for i, omega in enumerate((2.0, 3.0, 5.0), 1):
    val, _ = quad(lambda t: 4 * np.tanh(t) / np.cosh(t) ** 2 * np.cos(omega * t + np.pi / 2), -40, 40, epsabs=1e-13, limit=2000)
    show(f"melnikov{i}", [val])

# Time of half a libration and of one rotation at eps = 0 (exact, complete elliptic integral; SciPy takes the parameter m = k^2).
for name, w in (("half", -1e-4), ("full", 1e-4)):
    m = (w + 2) / 2  # H + 1 = w + 2; m < 1 libration, m > 1 rotation
    show(name, [2 * ellipk(m) if m < 1 else 2 * ellipk(1 / m) / np.sqrt(m)])
