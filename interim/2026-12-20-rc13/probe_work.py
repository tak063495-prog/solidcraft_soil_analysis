"""Find homogeneous displacement probes with a low incremental work ratio.
Every trial starts from the same equilibrated stress. This is only a search.
"""

import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "2026-12-20-rc10"))
from arc import F, Solver, plane


def metric(m):
    inv = m.stiffness(np.broadcast_to(plane.CE[:3], (len(m.w), 3, 3)))
    elastic = inv.solve(m.load)

    def project(v):
        return v - elastic * ((m.load @ v) / (m.load @ elastic))

    return inv, project


def normalize(m, v, target=1e-8):
    return v * (target / np.linalg.norm(m.full(v), axis=1).max())


def measure(m, old, v, gradient=False):
    strain = (m.B @ v).reshape(-1, 3)
    elastic = strain @ plane.CE.T
    new, D, _count = plane.return_map(old + elastic, F, tangent=gradient)
    delta = (new - old)[:, :3]
    den = np.sum(m.w * strain * elastic[:, :3])
    num = np.sum(m.w * strain * delta)
    q = num / den
    if not gradient:
        return q
    derivative = delta + np.einsum("nij,ni->nj", D, strain) - 2 * q * elastic[:, :3]
    return q, m.BT @ (m.w * derivative).ravel(), den


def optimize(m, old, v, sysmetric, n):
    inv, project = sysmetric
    v = normalize(m, project(v))
    step = 1.0
    for j in range(n):
        q, r, den = measure(m, old, v, True)
        z = project(inv.solve(r))
        if j % 20 == 0:
            print(j, q, np.sqrt(r @ z / den), flush=True)
        for k in range(12):
            other = normalize(m, project(v - step * z))
            if measure(m, old, other) < q:
                v = other
                step = min(8.0, step * 1.35)
                break
            step *= 0.5
        else:
            break
    return v


def search(work, key, kind):
    m = Solver()
    sysmetric = metric(m)
    file = work / (key + ".npz")
    with np.load(file) as z:
        old = z["stress"]
        u = z["u"]
    seed = (
        u[-1] - u[-2]
        if kind == 0
        else np.random.default_rng(kind).normal(size=len(m.load))
    )
    v = optimize(m, old, seed, sysmetric, 190)
    print(
        "result",
        key,
        kind,
        m.load @ v,
        [measure(m, old, v * scale) for scale in (0.01, 0.1, 1, 10, 100, -1)],
        flush=True,
    )
    with (work / f"probe-{key}-{kind}.npz").open("xb") as fp:
        np.savez_compressed(fp, v=v)


if __name__ == "__main__":
    search(Path(sys.argv[1]), sys.argv[2], int(sys.argv[3]))
