"""Compare sampled displacements and isolate the effect of restoring equilibrium."""

import argparse
import json
from pathlib import Path

import numpy as np
from audit import WIDTH, read
from compare_wet_joint_quadrature import P8, STEPS, arrays, references, require, sha
from refined import TILES, surface

HISTORY = {
    "plus": "cd215d565e232e7a2fa24a25f88ccff896c5505f11c0e964e6774785319aaa7f",
    "minus": "b46cb71018227a4febf2bfb431e5418f2bf05357c7207d4954188e80d4e7eeb2",
}
RESIDUAL = {
    "plus": "678d19888e95521a1e44a9bcd7a954842879fa9858254a5810e31edee0fa2cbb",
    "minus": "5ce464b70228bb3a8261e0fd1a9c9c4749a4d857727d9a054d73ec6ee4c9c262",
}
norm = np.linalg.norm


def partition(a, b, c):
    """Retain the signed cross term, including cancellation or reinforcement."""
    quad = b - a
    response = c - b
    total = c - a
    cross = 2 * float(np.vdot(quad, response))
    q2 = float(np.vdot(quad, quad))
    r2 = float(np.vdot(response, response))
    t2 = float(np.vdot(total, total))
    np.testing.assert_allclose(q2 + r2 + cross, t2, rtol=1e-11, atol=1e-40)
    denom = norm(c)
    return {
        "quadrature_m3": float(norm(quad)),
        "equilibrium_response_m3": float(norm(response)),
        "total_m3": float(norm(total)),
        "cross_m6": cross,
        "fine_m3": float(denom),
        "relative": float(norm(total) / denom) if denom > 0 else None,
    }


def integral(sign, old, fine):
    saved = arrays(P8 / sign / "residual.npz", RESIDUAL[sign])
    require(
        saved["child"].shape == saved["signed"].shape == (448, 380, 3),
        "invalid fixed-history refinement",
    )
    a = old["signed_area_integral"]
    b = saved["child"].sum(axis=1)
    c = fine["signed_area_integral"]
    np.testing.assert_allclose(b - saved["signed"].sum(axis=1), a, rtol=0, atol=1e-15)
    return {
        "total": partition(a, b, c),
        "by_stage": [
            partition(a[i : i + 64], b[i : i + 64], c[i : i + 64])
            for i in range(0, 448, 64)
        ],
    }


def distances(d):
    require(
        d.shape == (4156,) and np.isfinite(d).all() and np.all(d >= 0),
        "invalid distances",
    )
    outside = np.flatnonzero(d >= 1e-8)
    return {
        "first_at_or_above_10nm": int(outside[0]) + 1 if len(outside) else None,
        "count_at_or_above_10nm": len(outside),
        "at_849_m": float(d[848]),
        "maximum_m": float(d.max()),
        "maximum_step": int(d.argmax()) + 1,
        "stage_max_m": [float(x.max()) for x in np.split(d, np.cumsum(STEPS)[:-1])],
    }


def measure(folder, target):
    base, clock, old = references()
    full_clock = np.column_stack([clock, np.full(len(clock), WIDTH)])
    data = {}
    paths = {}
    split = {}
    for sign in TILES:
        path = folder / sign
        meta, _, fine, _ = read(path, sign, base, clock)
        split[sign] = integral(sign, old[sign], fine)
        free = np.isnan(surface(sign).constraint)
        a = arrays(P8 / sign / "kinematics.npz", HISTORY[sign])
        b = arrays(path / "kinematics.npz", meta["files"]["kinematics.npz"])
        for tag, record in (("old", a), ("new", b)):
            np.testing.assert_array_equal(record["clock"], full_clock)
            u = record["u"]
            require(
                u.shape == (4156, 750) and np.isfinite(u).all(), "invalid kinematics"
            )
            np.testing.assert_array_equal(a["u"][:, ~free], u[:, ~free])
            data[tag, sign] = u[:, free]
        paths[sign] = norm(data["old", sign] - data["new", sign], axis=1)
    for tag in ("old", "new"):
        paths[tag + "_shift"] = norm(data[tag, "plus"] - data[tag, "minus"], axis=1)
    with target.open("xb") as f:
        np.savez_compressed(f, clock=clock, **paths)
    return {
        "original_kinematics": HISTORY,
        "original_residual": RESIDUAL,
        "refined_kinematics": {s: sha(folder / s / "kinematics.npz") for s in TILES},
        "distances_sha256": sha(target),
        "distances": {k: distances(v) for k, v in paths.items()},
        "signed_integral": split,
        "continuum_certified": False,
    }


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("assertions required")
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("folder", type=Path)
    args = cli.parse_args()
    report = measure(args.folder, args.folder / "distances.npz")
    with (args.folder / "response.json").open("x", newline="\n") as f:
        print(json.dumps(report, indent=2, allow_nan=False), file=f)
