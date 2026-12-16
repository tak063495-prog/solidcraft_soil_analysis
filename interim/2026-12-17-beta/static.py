"""Separate static stress feasibility from displacement path validation."""

import argparse
import gzip
import hashlib
import json
import math
import sys
from pathlib import Path

import numpy as np
from scipy import sparse

HERE = Path(__file__).resolve().parent
INTERIM = HERE.parent
sys.path[:0] = [
    str(INTERIM / "2026-12-16-continued"),
    str(INTERIM / "2026-12-16-refinement"),
]
import rotation
from limit_proof import check_static
from verify_tri6 import plane, signature


def verify_discrete(src, stress):
    """Assemble nodal forces directly, without the plane model's matrices."""
    with np.load(src) as data:
        tri = data["cells"]
        nodes = data["coords"]
        free = data["free"]
        original = data["load"]
        factor = data["factor"].item()
    M = stress.reshape(len(tri), 3, 4)
    P = nodes[tri[:, :3]]
    mat = np.concatenate([np.ones_like(P[:, :, :1]), P], axis=2)
    area = np.linalg.det(mat) * 0.5
    assert min(area) > 0 and abs(sum(area) - 220) < 1.0e-8
    basis = np.linalg.inv(mat)[:, 1:, :].transpose(0, 2, 1)
    net = np.zeros_like(nodes)
    body = np.zeros_like(nodes)
    for k in range(3):
        u = np.full(3, 1.0 / 6)
        u[k] = 2.0 / 3
        der = [(4 * u[i] - 1) * basis[:, i] for i in range(3)]
        for i, j in [(0, 1), (1, 2), (2, 0)]:
            der.append(4 * (u[i] * basis[:, j] + u[j] * basis[:, i]))
            np.testing.assert_allclose(
                nodes[tri[:, i + 3]], (P[:, i] + P[:, j]) / 2, rtol=1e-12
            )
        for j, (gx, gz) in enumerate(x.T for x in der):
            xx, zz, xz, yy = M[:, k, :].T
            np.add.at(
                net,
                tri[:, j],
                np.column_stack([gx * xx + gz * xz, gz * zz + gx * xz])
                * (-area[:, None] / 3),
            )
        np.add.at(body[:, 1], tri[:, k + 3], -20 * area / 3)
    np.testing.assert_allclose(body.ravel()[free], original, atol=1e-12)
    res = net - body
    rf = np.linalg.norm(res.ravel()[free]) / np.linalg.norm(original)
    reaction = np.where(free.reshape(-1, 2), 0, res).sum(axis=0)
    xx, zz, xz, yy = M.reshape(-1, 4).T
    m = (xx + zz) / 2
    r = np.sqrt(((xx - zz) / 2) ** 2 + xz**2)
    phi = math.atan(math.tan(math.radians(20)) / factor)
    hi, lo = np.maximum(m + r, yy), np.minimum(m - r, yy)
    f = hi - lo - (hi + lo) * math.sin(phi) - 2 * (10 / factor) * math.cos(phi)

    assert rf < 1e-9 and np.linalg.norm(reaction - [0, 4400]) < 1e-7 and f.max() < 0
    return {
        "relative_residual": float(rf),
        "reaction_kn": reaction.tolist(),
        "yield_max_kpa": float(f.max()),
    }


def discrete(src):
    import clarabel as cl

    rec = json.loads((INTERIM / "2026-12-17-continuation/slope.json").read_bytes())
    assert hashlib.sha256(src.read_bytes()).hexdigest() == rec["sha256"]
    F = 1.35
    m = plane.Plane(4, 2)
    with np.load(src, allow_pickle=False) as a:
        assert (
            float(a["factor"]) == F
            and signature(a) == rec["mesh"]
            and not a["midpoints"]
        )
        for k in ["cells", "coords", "free", "ids", "load"]:
            np.testing.assert_array_equal(getattr(m, k), a[k])
        prior = a["stress"].copy()
        last = a["progress"][-1, 0]
    N = len(m.w)
    nd = len(m.load)
    assert N == 19200 and nd == 25680
    scale = 100.0
    T = math.tan(math.radians(20))
    s = T / math.hypot(T, F)
    c = 10 / math.hypot(T, F)

    def evaluate(stress, p):
        eq = m.BT @ (stress[:, :3] * m.w).ravel() - p * m.load
        Sn = np.zeros((N, 3, 3))
        Sn[:, 0, 0], Sn[:, 1, 1], Sn[:, 0, 1], Sn[:, 2, 2] = stress.T
        Sn[:, 1, 0] = Sn[:, 0, 1]
        eig = np.linalg.eigvalsh(Sn)
        f = (1 - s) * eig[:, 2] - (1 + s) * eig[:, 0] - 2 * c
        return {
            "load_fraction": p,
            "residual": float(np.linalg.norm(eq) / m.norm),
            "max_dof_imbalance_kN": float(np.max(np.abs(eq))),
            "max_yield_function_kPa": float(f.max()),
            "over_1e_minus_8": int((f > 1e-8).sum()),
        }

    stats = {
        "mesh": rec["mesh"],
        "source": rec["sha256"],
        "elements": len(m.cells),
        "points": N,
        "free": nd,
        "F": F,
        "original": evaluate(prior, last),
        "proportional": evaluate(prior / last, 1.0),
    }

    gap = 0.05
    # Unknowns are (mean, half difference, shear) in units of 100 kPa.
    R = sparse.kron(
        sparse.eye(N),
        np.array([[1.0, 1.0, 0], [1.0, -1.0, 0], [0.0, 0.0, 1.0]]),
        format="csr",
    )
    E = m.BT @ sparse.diags(np.repeat(m.w.ravel(), 3)) @ R
    d = 1 / np.sqrt(np.asarray(E.multiply(E).sum(axis=1)).ravel())
    A = sparse.vstack(
        (sparse.diags(d) @ E, -sparse.diags(np.tile([s, 1.0, 1.0], N))), format="csc"
    )
    b = np.r_[d * m.load / scale, np.tile([(c - gap) / scale, 0.0, 0.0], N)]
    cones = [cl.ZeroConeT(nd)] + [cl.SecondOrderConeT(3) for j in range(N)]
    opts = cl.DefaultSettings()
    opts.verbose = False
    opts.max_threads = 1
    opts.tol_feas = 1e-10
    opts.max_iter = 70
    old = prior[:, :3] @ np.array([[0.5, 0.5, 0], [0.5, -0.5, 0], [0, 0, 1]]) / scale
    sol = cl.DefaultSolver(
        sparse.eye(3 * N, format="csc"), -old.ravel(), A, b, cones, opts
    ).solve()
    if str(sol.status) != "Solved":
        raise ValueError("no stress solution")
    x = np.asarray(sol.x) * scale
    stress = np.column_stack(((R @ x).reshape(N, 3), x[::3]))
    stats.update(
        stress_only=evaluate(stress, 1.0),
        iterations=sol.iterations,
        solver=str(sol.status),
        note="Independent stresses only. No strain compatibility, flow rule, or displacement path enforced.",
    )

    assert (
        stats["stress_only"]["residual"] < 1e-9
        and stats["stress_only"]["max_yield_function_kPa"] < 0
    )
    assert np.all(np.isfinite(stress))

    stats["independent"] = verify_discrete(src, stress)
    return stats, stress


def section():
    file = INTERIM / "2026-12-16-refinement/data/stress-8-1375.json.gz"
    data = file.read_bytes()
    proof = json.loads(gzip.decompress(data))
    assert proof["kind"] == "static" and proof["factor_milli"] == 1375
    return {
        "source": hashlib.sha256(data).hexdigest(),
        "support": {
            str(k): check_static(dict(proof, factor_milli=k)) for k in (1350, 1375)
        },
        "exclusion": rotation.check(rotation.generate()),
    }


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("source", type=Path)
    p.add_argument("out", type=Path)
    a = p.parse_args()
    if not __debug__:
        p.error("assertions required")
    a.out.mkdir()
    record, sigma = discrete(a.source)
    record["section"] = section()
    np.savez_compressed(a.out / "stress.npz", stress=sigma)
    (a.out / "static.json").write_text(
        json.dumps(record, indent=2, allow_nan=False) + "\n",
        encoding="utf8",
        newline="\n",
    )
    print(record["independent"])
