"""A rigid moving region with a polygonal internal boundary.

The generator suggests rounded coordinates. The verifier uses only integers.
All variables use metres, kN, kPa before conversion to integer coordinates.
"""

import json
import sys
from pathlib import Path

import numpy as np

sys.path.insert(
    0, str(Path(__file__).resolve().parent.parent / "2026-12-16-priorities")
)
import itertools

from limit_proof import GEOM_SHA, HI, LO, UNIT, require, setup


def generate():
    n = 32768
    # Slightly inside the geometric constraint at the toe. Rounding is
    # independent at each vertex. No optimizer tolerances enter check().
    a, h, k = 9.14735662, 23.83584, 31.35454
    p = np.array([a - h, 10 - k])
    r = np.array([32 - h, -k])
    theta = np.arctan2([p[1], r[1]], [p[0], r[0]])
    t = np.linspace(0, 1, n + 1)
    z = theta[0] + t * (theta[1] - theta[0])
    radius = np.linalg.norm(p) * (np.linalg.norm(r) / np.linalg.norm(p)) ** t
    x = np.stack([np.cos(z), np.sin(z)], axis=1) * radius[:, None] + [h, k]
    x[0] = [a, 10]
    x[-1] = [32, 0]
    d = 10**13
    return {
        "unit": d,
        "center": np.rint(np.array([h, k]) * d).astype(np.int64).tolist(),
        "vertices": np.rint(x * d).astype(np.int64).tolist(),
        "factor_milli": 1398,
    }


def check(data):
    k = data["factor_milli"]
    # Pinned mesh, boundary and integer bounds on tan(20 deg).
    X, T, M = setup(1, k)
    require(
        np.all(X >= 0)
        and np.all(X[:, 1] <= 10 * M)
        and np.all(X[:, 0] + 2 * X[:, 1] <= 32 * M),
        "different footprint",
    )
    e = X[T[:, 1:]] - X[T[:, :1]]
    area = e[:, 0, 0] * e[:, 1, 1] - e[:, 0, 1] * e[:, 1, 0]
    require(np.all(area > 0) and area.sum() == 440 * M * M, "different area")
    d = data["unit"]
    (h, b), v = data["center"], data["vertices"]
    require(
        type(d) is int
        and d > 0
        and type(h) is type(b) is int
        and len(v) >= 3
        and all(type(x) is type(z) is int for x, z in v),
        "integer coordinates required",
    )
    require(
        0 < v[0][0] < 12 * d and v[0][1] == 10 * d and v[-1] == [32 * d, 0],
        "wrong endpoints",
    )
    require(
        all(0 < z < 10 * d and x + 2 * z < 32 * d for x, z in v[1:-1]), "outside soil"
    )
    f = k * (UNIT // 1000)
    opening = 0
    for (x, z), (y, w) in itertools.pairwise(v):
        dx, dz = y - x, w - z
        require(dx > 0, "folded interface")
        # v=(-z+b,x-h), inward normal times ds=(-dz,dx).
        # The jump is affine, its tangential projection is constant.
        # The normal projection increases along this directed chord.
        normal = dx * (x - h) + dz * (z - b)
        shear = dx * (b - z) + dz * (x - h)
        require(normal >= 0 and f * normal >= HI * abs(shear), "unbounded dissipation")
        opening += 2 * normal + dx * dx + dz * dz
    # Closed counterclockwise boundary. Six times the first moment
    # about x=h, positive in the direction of gravity.
    poly = [*v, [12 * d, 10 * d]]
    moment = sum(
        (x * w - z * y) * (3 * h - x - y)
        for (x, z), (y, w) in zip(poly, poly[1:] + poly[:1], strict=True)
    )
    upper = 30 * UNIT * d * opening
    gravity = 20 * LO * moment
    require(0 < upper < gravity, "gravity does not exceed internal work")
    return {
        "geometry": GEOM_SHA,
        "segments": len(v) - 1,
        "factor_milli": k,
        "unit": d,
        "center": [h, b],
        "start": v[0],
        "work_upper_ticks": str(upper),
        "gravity_ticks": str(gravity),
        "ratio_upper": (upper * 10**12 // gravity + 1) / 10**12,
    }


if __name__ == "__main__":
    print(json.dumps(check(generate()), indent=2))
