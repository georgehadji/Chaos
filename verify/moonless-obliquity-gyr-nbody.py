"""Study moonless-obliquity-gyr: integrate again from a state of an archive of Zenodo record 4299102, with the settings of its run.py (own REBOUND environment,
python/nbody/). Writes t k h q p of the Earth, ten lines per snapshot interval (every tenth line is on a snapshot,
to the step); t in years of the code (365.2568983 days) from the chosen state. The time of the archive is not used: it drifts by rounding, see moonless-obliquity-gyr-archive.jl.

    python verify/moonless-obliquity-gyr-nbody.py archive.bin snapshot myr out.txt      snapshot 0: the first state; myr < 0: into the past
"""
import struct
import sys

import numpy as np
import rebound
import reboundx
from reboundx import constants

YEAR = 2 * np.pi
COUNT = 453036        # steps between two snapshots
STEP = np.sqrt(65) * YEAR / 365.25


def fields(b, o):
    d = {}
    while True:
        ty, _, size = struct.unpack("<IIQ", b[o:o + 16])
        d[ty] = o + 16
        o += 16 + size
        if ty == 9999:
            return d, o


def load(path, snapshot):
    """Masses and inertial states (9 x 6). A snapshot lacks the last half drift, which is added here: two-body motion of each Jacobi coordinate over half a step."""
    with open(path, "rb") as f:
        b = f.read(20000)
        head, stop = fields(b, 64)
        first, nxt = fields(b, stop + 8)
        if snapshot:
            f.seek((snapshot - 1) * (nxt - stop))
            b = f.read(nxt + 8)
    p = np.frombuffer(b, "<f8", 144, (first[104] if snapshot else head[85])).reshape(9, 16)
    with open(path, "rb") as f:
        m = np.frombuffer(f.read(20000), "<f8", 144, head[85]).reshape(9, 16)[:, 9]
    if not snapshot:
        return m, p[:, :6]
    x, com, total, p = np.empty((9, 6)), p[0, :6].copy(), np.cumsum(m), p.copy()
    com[:3] += STEP / 2 * com[3:]
    for j in range(1, 9):
        two = rebound.Simulation()
        two.add(m=total[j])
        two.add(m=0, x=p[j, 0], y=p[j, 1], z=p[j, 2], vx=p[j, 3], vy=p[j, 4], vz=p[j, 5])
        two.integrator = "whfast"
        two.dt = STEP / 2
        two.steps(1)
        a, b_ = two.particles[1], two.particles[0]
        p[j, :6] = a.x - b_.x, a.y - b_.y, a.z - b_.z, a.vx - b_.vx, a.vy - b_.vy, a.vz - b_.vz
    for j in range(8, 0, -1):                       # Jacobi to inertial, from the outermost body inwards
        com = com - m[j] / total[j] * p[j, :6]
        x[j] = com + p[j, :6]
    x[0] = com
    return m, x


def elements(m, x):
    d = x[3] - m[:3] @ x[:3] / m[:3].sum()
    r, v = d[:3], d[3:]
    h = np.cross(r, v)
    n = h / np.linalg.norm(h)
    e = np.cross(v, h) / m[:4].sum() - r / np.linalg.norm(r)
    c = np.sqrt((1 + n[2]) / 2)
    p, q = n[0] / (2 * c), -n[1] / (2 * c)
    return e @ [1 - 2 * p * p, 2 * p * q, -2 * p * c], e @ [2 * p * q, 1 - 2 * q * q, 2 * q * c], q, p


def main():
    path, snapshot, myr, out = sys.argv[1], int(sys.argv[2]), float(sys.argv[3]), sys.argv[4]
    m, x = load(path, snapshot)
    sim = rebound.Simulation()
    for mj, xj in zip(m, x):
        sim.add(m=mj, x=xj[0], y=xj[1], z=xj[2], vx=xj[3], vy=xj[4], vz=xj[5])
    sim.integrator = "whckl"
    sim.dt = np.copysign(STEP, myr)
    sim.integrator.safe_mode = 0
    sim.integrator.keep_unsynchronized = 1
    extras = reboundx.Extras(sim)
    gr = extras.load_force("gr_potential")
    extras.add_force(gr)
    gr.params["c"] = constants.C
    with open(out, "w") as f:
        done = 0
        for k in range(1, round(abs(myr) * 1000) + 1):
            steps = round(COUNT * k / 10)
            sim.steps(steps - done)
            done = steps
            sim.synchronize()
            y = np.array([[b.x, b.y, b.z, b.vx, b.vy, b.vz] for b in sim.particles[:4]])
            print(repr(float(done * sim.dt / YEAR)), *(repr(float(a)) for a in elements(m, y)), file=f)


if __name__ == "__main__":
    main()
