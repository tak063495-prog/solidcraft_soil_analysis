"""Differentiate a sequence of original Tri6 equilibria with respect to the load levels."""

import argparse
import hashlib
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "2026-12-16-continued"))
from original_tri6 import plane, require
from probe import Probe, determinant_sign
from search import F, initial, probe, write

__all__ = [
    "HERE",
    "F",
    "Probe",
    "gradients",
    "load",
    "plane",
    "probe",
    "require",
    "run",
    "stress_map",
    "write",
    "yield_margin",
]


def stress_map(t):
    # Four columns of the stress return, evaluated with exactly the same active set.
    eye = np.eye(4)

    def apply(cols):
        return plane.return_map(
            t, F, trial_jac=np.broadcast_to(eye[:, cols], (len(t), 4, 3))
        )

    stress, j, _ = apply([0, 1, 2])
    _, k, _ = apply([3, 0, 1])
    return stress, np.concatenate((j, k[:, :, :1]), axis=2)


def yield_margin(t):
    mean, dev, tau, y = (t @ plane.BASE.T).T
    r = np.hypot(dev, tau)
    p = np.column_stack((mean + r, mean - r, y))
    z = np.hypot(plane.TAN, F)
    return (1 - plane.TAN / z) * p.max(1) - (1 + plane.TAN / z) * p.min(1) - 20 / z


def gradients(m, state, levels, u, point, *, incremental=False, observe=None):
    count = len(levels)
    prev = state.hist[-1]
    s = state.stress
    ds = np.zeros((len(s), 4, count))
    values = []
    du = []
    for i, (q, v) in enumerate(zip(levels, u, strict=True)):
        t = s + (m.B @ (v - prev)).reshape(-1, 3) @ plane.CE.T
        s, J = stress_map(t)
        D = J @ plane.CE
        lu = m.stiffness(D[:, :3])
        rhs = -m.BT @ (m.w[:, :, None] * (J[:, :3] @ ds[:, :, : i + 1])).reshape(
            -1, i + 1
        )
        rhs[:, i] = m.load
        direction = lu.solve(rhs)
        dd = np.zeros((len(m.load), count))
        dd[:, : i + 1] = direction
        du.append(dd)
        dt = ds + plane.CE @ (m.B @ dd).reshape(-1, 3, count)
        if observe is not None:
            observe(i, t, dt)
        ds = J @ dt
        f = yield_margin(t)
        h = 1.0e-9
        p = t[point]
        grad = (
            yield_margin(p + h * dt[point].T) - yield_margin(p - h * dt[point].T)
        ) / (2 * h)
        print(
            "step",
            i,
            q,
            determinant_sign(lu),
            round(f[point], 7),
            np.round(grad[: i + 1], 3),
            flush=True,
        )
        values.append((f[point], grad))
        prev = v
    # Each solve gives the change in displacement since the preceding
    # equilibrium. Stored FE fields and the sweep predictor use total u.
    return (np.stack(du) if incremental else np.cumsum(du, axis=0)), values


def load(m, src, k):
    with np.load(src) as a:
        require(0 < k < len(a["u"]), "invalid prefix")
        u = a["u"][k:]
        levels = a["progress"][k:, 0]
    base = initial(m, src, [k])[k]
    return base, levels, u


def run(opt):
    m = Probe()
    base, levels, u = load(m, opt.src, opt.keep)
    require(0 <= opt.point < len(base.stress), "invalid integration point")
    du, v = gradients(m, base, levels, u, opt.point, incremental=True)
    np.savez(
        opt.out,
        total_du=np.cumsum(du, axis=0),
        increment_du=du,
        sha256=hashlib.sha256(opt.src.read_bytes()).hexdigest(),
        point=opt.point,
        levels=levels,
        keep=opt.keep,
        f=[a[0] for a in v],
        grad=[a[1] for a in v],
    )
    print("weight", -v[-1][1] / v[-1][1][-1], flush=True)


if __name__ == "__main__":
    cli = argparse.ArgumentParser()
    cli.add_argument("src", type=Path)
    cli.add_argument("out", type=Path)
    cli.add_argument("--keep", type=int, default=54)
    cli.add_argument("--point", type=int, default=18716)
    run(cli.parse_args())
