"""Evaluate the same continuous normal operator at each of six C-02 histories."""

import argparse
import json
from pathlib import Path

import numpy as np
from normal_load import ROOT, SHAPE_NORM, assemble, integrate_load
from normal_load_history import DEPTH, HERE
from traction_replay import HASHES, P8, digest, geometry, sources

SECOND = HERE.with_name("2026-12-12-contact-refinement") / "second"
POINTS = (2660, 10640, 42560)
KN = 1e6


def paths(g, side, folders):
    clock, _, base, ids, other, indices, _, hashes = sources(g, side)
    data = json.loads((SECOND / side / "hierarchy.json").read_bytes())
    expected = data["kinematics_sha256"]
    if data["sign"] != side or expected[0] != hashes["kinematics.npz"]:
        raise ValueError("changed hierarchy")
    fixed = ~np.isnan(g.constraint)
    for points, root, sha in zip(POINTS, (P8, *folders), expected, strict=True):
        path = root / side / "kinematics.npz"
        if digest(path) != sha:
            raise ValueError("changed displacement record")
        with np.load(path, allow_pickle=False) as kin:
            np.testing.assert_array_equal(kin["clock"], clock)
            u = kin["u"]
        if u.shape != (4156, 750) or not np.isfinite(u).all() or np.max(abs(u)) > 0.1:
            raise ValueError("unexpected displacements")
        np.testing.assert_array_equal(u[:, fixed], base.reshape(len(u), -1)[:, fixed])
        yield points, sha, clock, u, ids, other, indices


def pressure(u, ids, other, indices, depth, stop=None):
    vertical = u[:, 2::3]
    gaps = vertical[:, ids] - vertical[:, other]
    coeff = -(gaps[:, indices] @ ROOT.T)
    normal = np.empty_like(gaps)
    radius = np.empty(len(gaps))
    for i, c in enumerate(coeff):
        if i % 32 == 0 and stop and stop.exists():
            raise InterruptedError("pressure stop requested")
        local, mass = integrate_load(c, depth)
        normal[i] = -KN * assemble(local, indices)
        radius[i] = KN * SHAPE_NORM * mass
    return normal, radius


def store(root, side, points, sha, normal, radius):
    if points == 2660:
        old = json.loads((HERE / "normal-load-values.json").read_bytes())[side]
        if len(old) != 182:
            raise ValueError("missing partial load")
        for i, row, _ in old:
            np.testing.assert_allclose(
                normal[i - 1], -np.array(row), rtol=0, atol=1e-14
            )
    with (root / f"{side}-{points}.npz").open("xb") as f:
        np.savez(f, normal=normal, radius=radius, source=sha, depth=DEPTH)


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    for key in ("first", "second", "output"):
        cli.add_argument(key, type=Path)
    args = cli.parse_args()
    if not __debug__:
        raise ValueError("assertions required")
    g = geometry()
    args.output.mkdir(parents=True, exist_ok=False)
    for side in HASHES:
        for n, sha, clock, u, ids, other, indices in paths(
            g, side, (args.first, args.second)
        ):
            force, rad = pressure(u, ids, other, indices, DEPTH, args.output / "stop")
            store(args.output, side, n, sha, force, rad)
            print(side, n, rad.max(), flush=True)
