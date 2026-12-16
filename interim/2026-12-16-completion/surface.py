"""Two rotated Duffy rules and six branch probes per triangular subcell."""

import subprocess
import sys
import time
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
R = HERE.parent / "2026-12-16-refinement"
sys.path.insert(0, str(R))

from contact import quadrature, require, shape_at


def rules(a, b, rotation):
    w, p, _ = quadrature(a)
    v, q, _ = quadrature(b)
    require(abs(w.sum() - 1) < 1e-13 and abs(v.sum() - 1) < 1e-13, "invalid quadrature")
    positions = np.zeros((56, 3))
    weights = np.zeros(56)
    positions[: len(w)] = np.roll(p, rotation, axis=1)
    positions[len(w) : len(w) + len(v)] = np.roll(q, (rotation + 1) % 3, axis=1)
    require(len(w) + len(v) == 50, "invalid size")
    positions[50:53] = np.eye(3)
    positions[53:] = (1 - np.eye(3)) / 2
    weights[: len(w)] = w
    weights[len(w) : len(w) + len(v)] = v
    return np.r_[len(w), positions.ravel(), weights]


def integrate(
    exe,
    history,
    ix,
    stick,
    tol,
    workers=3,
    order=(5, 5),
    rotation=0,
    start=3,
    depth=12,
    exponent=0.5,
    guard=9,
    cache=None,
    interpolation=0.0,
    memory=0,
):
    n = len(history) - 1
    require(
        0 <= memory <= guard <= depth <= 18
        and 0 <= start <= min(depth, 6)
        and 0 < workers <= 16
        and 0 < tol
        and 0 <= interpolation
        and rotation in (0, 1, 2),
        "invalid surface options",
    )
    rule = rules(*order, rotation)
    matrix = shape_at(rule[1:169].reshape(56, 3))
    projector = np.linalg.pinv(matrix)
    np.testing.assert_allclose(projector @ matrix, np.eye(15), rtol=0, atol=5e-15)
    f = np.zeros((n, 25, 2))
    e = np.zeros_like(f)
    meta = []
    starttime = time.perf_counter()
    for face, indices in enumerate(ix):
        coeff = np.empty((0, 0, 2)) if cache is None else cache[face]
        config = np.r_[
            workers,
            n,
            int(stick),
            start,
            depth,
            tol,
            exponent,
            rule[0],
            min(guard, depth),
            len(coeff),
            coeff.ravel(),
            rule[1:],
            interpolation,
            projector.ravel(),
        ]
        buf = np.r_[config, history[:, indices].ravel()].astype("<f8").tobytes()
        output = subprocess.run(
            [exe, str(memory)], input=buf, stdout=subprocess.PIPE, check=True
        )
        d = np.frombuffer(output.stdout, "<f8").reshape(n, 65)
        require(np.isfinite(d).all(), "invalid cubature")
        f[:, indices] += d[:, :30].reshape(n, 15, 2)
        e[:, indices] += d[:, 30:60].reshape(n, 15, 2)
        meta.append(d[:, 60:])
        print(
            "face",
            len(meta),
            round(time.perf_counter() - starttime, 2),
            int(d[0, 64]),
            "max cells",
            int(d[:, 62].max()),
            "depth",
            int(d[:, 61].max()),
            "hits",
            int(d[:, 63].sum()),
            flush=True,
        )
    return f, e, np.stack(meta)
