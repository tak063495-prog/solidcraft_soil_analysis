"""Sandwich the area of nonzero accumulated slip on the two closed P4 faces."""

import argparse
import json
import math
from pathlib import Path

import numpy as np
from local_history import CASES, HERE, verify
from passive import project
from resultant import digest
from trace_bound import chain, loc

DEPTH = 11
RATIO = 1.5
ROUND_M = 1e-14


def classify(basis, nodal_jump, radius):
    """Sufficient conditions for exclusion/inclusion of zero in each friction disk."""
    assert math.isfinite(radius) and radius >= 0
    values = basis @ nodal_jump
    # Two disjoint sets of 15 nodes. The Euclidean row norm bounds the vector
    # error as well, since the three Cartesian blocks have the same row.
    gain = np.sqrt(2 * np.einsum("bij,bij->bi", basis, basis))
    error = gain * (1 + 1e-10) * radius + ROUND_M
    assert np.all(np.isfinite(values))
    tangential = values[:, :, :2]
    normal = values[:, :, 2]
    closed = (normal + error < 0).all(axis=1)
    spread = math.hypot(1, RATIO) * error
    limit = -RATIO * normal
    # Convexity: a whole patch stays at zero if it started at zero.
    length = np.hypot(tangential[:, :, 0], tangential[:, :, 1])
    inside = closed & (length + spread < limit).all(axis=1)
    # A *single* separating direction is required across the whole patch.
    # Any admissible final slip then has positive projection on it.
    direction = tangential.mean(axis=1)
    direction /= np.maximum(np.linalg.norm(direction, axis=1), 1e-30)[:, None]
    projection = np.einsum("bij,bj->bi", tangential, direction)
    outside = closed & (projection - spread > limit).all(axis=1)
    assert not np.any(inside & outside)
    return inside, outside, closed


def accumulate(ever_possible, jumps, radius, root, children, depth):
    """Return integer area counts at fixed resolution; never clear past candidates."""
    assert 0 <= depth <= DEPTH and ever_possible.shape == (2 * 4**depth,)
    assert jumps.shape == (2, 15, 3) and ever_possible.dtype == bool
    lower = current = covered = 0
    for face, jump in enumerate(jumps):
        indices = np.array([face])
        basis = root
        for level in range(depth + 1):
            inside, outside, closed = classify(basis, jump, radius)
            stride = 4 ** (depth - level)
            lower += int(outside.sum()) * stride
            last = level == depth
            if last:
                assert closed.all(), "unresolved closure at final subdivision"
            possible = ~inside if last else outside
            current += int(possible.sum()) * stride
            # Morton-style index: every descendant of a parent occupies a
            # contiguous run at the maximum depth, independent of the step.
            ever_possible.reshape(-1, stride)[indices[possible]] = True
            pending = ~(inside | possible)
            covered += int((~pending).sum()) * stride
            if not np.any(pending):
                break
            assert not last
            indices = (4 * indices[pending, None] + np.arange(4)).reshape(-1)
            basis = (children @ basis[pending, None]).reshape(-1, 15, 15)
    total = ever_possible.size
    assert covered == total
    upper = int(ever_possible.sum())
    assert 0 <= lower <= current <= upper <= total
    return {"lower": lower, "instantaneous_candidates": current, "upper": upper}


def patches():
    vertices = np.array([[[0, 0], [1, 0], [0, 1]]])
    return chain.face.base.prev.transform(vertices), loc.subdivision()


def measure(label, depth=DEPTH):
    if not __debug__ or label not in CASES or not 0 <= depth <= DEPTH:
        raise ValueError("checked closed history and supported depth required")
    local = HERE / f"{label}-local.json"
    cache = HERE / f"{label}-hinge.npz"
    rows = verify(json.loads(local.read_bytes()))
    side = label.split("-")[0]
    mesh, reducers, _, law, _ = chain.face.setup(side)
    assert (
        law["friction_coefficient"]
        * law["normal_stiffness_kpa_m"]
        / law["tangential_stiffness_kpa_m"]
        == RATIO
    )
    with np.load(cache, allow_pickle=False) as data:
        u = data["u"]
    assert len(u) == len(rows) and np.max(np.abs(u)) < 0.01
    assert len(mesh) == 2
    nodes = reducers[0].g.nodes
    history = []
    midpoint = []
    for j, (ids, _, _, sign, areas, _) in enumerate(mesh):
        assert len(np.unique(ids)) == 30 and sign == 1
        assert math.isclose(areas.sum(), 0.5, abs_tol=1e-13, rel_tol=0)
        corners = np.array([[0, 0], [j, 1 - j], [1, 1]])
        for indices in ids:
            np.testing.assert_array_equal(
                nodes[indices, :2], np.array(chain.face.base.prev.ALPHA) @ corners / 4
            )
        (index,) = np.flatnonzero((nodes[ids[0], :2] == 0.5).all(axis=1))
        midpoint.append(ids[:, index])
        nodal = u.reshape(len(rows), -1, 3)
        history.append(nodal[:, ids[1]] - nodal[:, ids[0]])
    root, children = patches()
    # A single passive probe on the shared edge. Both faces must trace the
    # same pair of nodes, so it has no quadrature weight and is counted once.
    np.testing.assert_array_equal(*midpoint)
    a, b = midpoint[0]
    slip = np.zeros((1, 2))
    error = np.zeros(1)
    ever_possible = np.zeros(2 * 4**depth, dtype=bool)
    bounds = []
    for row, jump, v in zip(rows, np.stack(history, axis=1), nodal, strict=True):
        radius = row["local_radius_m"]
        count = accumulate(ever_possible, jump, radius, root, children, depth)
        slip, error = project(
            (v[b] - v[a])[None],
            slip,
            error,
            np.array([math.sqrt(2) * (1 + 1e-10) * radius + ROUND_M]),
            RATIO,
        )
        length = float(np.linalg.norm(slip))
        bounds.append(
            {
                "step": row["step"],
                **count,
                "midpoint_min_m": max(0.0, length - float(error[0])),
                "midpoint_max_m": length + float(error[0]),
            }
        )
    return {
        "case": label,
        "depth": depth,
        "total_units_per_m2": ever_possible.size,
        "local_sha256": digest(local),
        "cache_sha256": digest(cache),
        "midpoint_nodes": [int(a), int(b)],
        "full_history_relative_upper": None,
        "rows": bounds,
    }


def main():
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("output", type=Path)
    cli.add_argument("--check", action="store_true")
    args = cli.parse_args()
    data = {label: measure(label) for label in CASES}
    if args.check:
        assert json.loads(args.output.read_bytes()) == data
    else:
        with args.output.open("x", encoding="utf8", newline="\n") as f:
            print(json.dumps(data, indent=2, allow_nan=False), file=f)


if __name__ == "__main__":
    main()
