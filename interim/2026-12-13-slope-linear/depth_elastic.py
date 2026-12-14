"""Measure diagonal sensitivity with an elastic Tet10 gravity solve, without a plastic verdict."""

import argparse
import json
from itertools import combinations
from pathlib import Path

import numpy as np
from depth_history import (
    DEPTHS,
    GEOMETRY,
    HERE,
    REFERENCE,
    load,
    load_reference,
    require,
    sample_nodes,
    slope_mesh,
)
from griffiths_prism import EDGES, split
from scipy.sparse import coo_matrix
from scipy.sparse.linalg import spsolve

OUT = HERE / "depth-elastic.json"
AXES = [0, 2]


def element_blocks(xyz, young, poisson, weight):
    """Integrate the straight-sided P2 stiffness and constant body force exactly."""
    edges = xyz[:, 1:] - xyz[:, :1]
    volume = np.linalg.det(edges) / 6
    require(
        np.all(volume > 0) and young > 0 and -1 < poisson < 0.5 and weight > 0,
        "invalid elastic input",
    )
    mu = young / (2 * (1 + poisson))
    lam = 2 * mu * poisson / (1 - 2 * poisson)
    # Four symmetric degree-two quadrature points, expressed in barycentric coordinates.
    low = (5 - np.sqrt(5)) / 20
    rule = low + np.eye(4) / np.sqrt(5)
    grad = np.linalg.inv(edges).transpose(0, 2, 1)
    grad = np.concatenate([-grad.sum(axis=1, keepdims=True), grad], axis=1)
    blocks = np.zeros((len(xyz), 10, 2, 10, 2))
    for n in rule:
        g = np.empty((len(xyz), 10, 3))
        g[:, :4] = (4 * n - 1)[None, :, None] * grad
        for k, (i, j) in enumerate(EDGES):
            g[:, 4 + k] = 4 * (n[i] * grad[:, j] + n[j] * grad[:, i])
        dot = g @ g.transpose(0, 2, 1)
        for a, i in enumerate(AXES):
            for b, j in enumerate(AXES):
                component = blocks[:, :, a, :, b]
                if a == b:
                    component += mu * dot
                component += (
                    mu * g[:, :, j, None] * g[:, None, :, i]
                    + lam * g[:, :, i, None] * g[:, None, :, j]
                )
    # The integral of a corner shape is -V/20, that of an edge shape is +V/5.
    force = np.zeros((len(xyz), 10, 2))
    force[:, :4, 1] = weight * volume[:, None] / 20
    force[:, 4:, 1] = -weight * volume[:, None] / 5
    return blocks.reshape(-1, 20, 20) * (volume[:, None, None] / 4), force.reshape(
        -1, 20
    )


def assemble(mesh, material):
    xyz = np.asarray(mesh["nodes"])
    cells = np.asarray(mesh["tetrahedra10"])
    for i, (a, b) in enumerate(EDGES):
        midpoint = (xyz[cells[:, a]] + xyz[cells[:, b]]) / 2
        require(
            np.allclose(xyz[cells[:, 4 + i]], midpoint, atol=1e-12, rtol=0),
            "curved or misnumbered element",
        )
    dofs = (2 * cells[:, :, None] + np.arange(2)).reshape(-1, 20)
    force = np.zeros(2 * len(xyz))
    values = np.empty((len(cells), 20, 20))
    for start in range(0, len(cells), 256):
        rows = slice(start, start + 256)
        values[rows], f = element_blocks(
            xyz[cells[rows, :4]],
            material["young_kpa"],
            material["poisson"],
            material["unit_weight_kn_m3"],
        )
        np.add.at(force, dofs[rows], f)
    row = np.repeat(dofs, 20, axis=1)
    col = np.tile(dofs, (1, 20))
    stiffness = coo_matrix(
        (values.ravel(), (row.ravel(), col.ravel())), shape=(force.size,) * 2
    ).tocsc()
    free = np.ones((len(xyz), 2), bool)
    for axis, key in enumerate(("fixed_x", "fixed_z")):
        free[mesh["node_sets"][key], axis] = False
    return stiffness, force, free.ravel()


def solve(mesh, material):
    k, f, free = assemble(mesh, material)
    expected = mesh["regions"][0]["volume_m3"] * material["unit_weight_kn_m3"]
    require(abs(f[1::2].sum() + expected) < 1e-11 * expected, "wrong resultant")
    u = np.zeros_like(f)
    u[free] = spsolve(k[free, :][:, free], f[free], use_umfpack=False)
    residual = k @ u - f
    ratio = np.linalg.norm(residual[free]) / np.linalg.norm(f[free])
    reactions = np.where(free, 0, residual).reshape(-1, 2)
    total = reactions + f.reshape(-1, 2)
    x, z = np.asarray(mesh["nodes"])[:, AXES].T
    imbalance = np.linalg.norm(total.sum(axis=0)) / expected
    moment = abs(x @ total[:, 1] - z @ total[:, 0]) / (expected * x.max())
    require(
        max(ratio, imbalance, moment) < 1e-9 and np.isfinite(u).all(),
        "unbalanced elastic solve",
    )
    return u.reshape(-1, 2), {
        "force_residual_ratio": float(ratio),
        "support_imbalance_ratio": float(imbalance),
        "moment_imbalance_ratio": float(moment),
        "work_kn_m": float(u @ f),
    }


def planes(mesh, depths=DEPTHS):
    xyz = np.asarray(mesh["nodes"])
    maps = []
    for d in depths:
        ids = np.flatnonzero(xyz[:, 1] == float(d))
        maps.append(ids[np.lexsort((xyz[ids, 2], xyz[ids, 0]))])
    grid = np.stack(maps)
    require(
        np.array_equal(np.sort(grid.ravel()), np.arange(len(xyz)))
        and np.all(xyz[grid][:, :, AXES] == xyz[grid[0]][:, AXES]),
        "different slice nodes",
    )
    return grid


def peaks(u, indices):
    field = u[indices]
    diff = np.array(
        [
            np.linalg.norm(field[a] - field[b], axis=1)
            for a, b in combinations(range(len(field)), 2)
        ]
    )
    return np.max(diff, axis=0) * 1000


def audit(divisions, reference):
    mesh, _ = slope_mesh(load(GEOMETRY), divisions)
    xyz = np.array(mesh["nodes"])
    points = sample_nodes(mesh, reference)
    subset = np.asarray([points[d] for d in DEPTHS])
    grid = planes(mesh)
    results = {}
    front = None
    for order in ("original", "reverse", "x"):
        test = split(mesh, order)
        u, check = solve(test, reference["material"])
        if order == "original":
            front = u[grid]
        if order == "reverse":
            reflection = float(np.max(np.abs(u[grid[::-1]] - front)))
            require(reflection < 1e-11, "reflection control failed")
            check["max_reflection_error_m"] = reflection
        incident = np.bincount(np.ravel(test["tetrahedra10"]), minlength=len(xyz))
        common = peaks(u, subset)
        full = peaks(u, grid)
        worst = int(np.argmax(common))
        results[order] = {
            **check,
            "node_102_counts": incident[subset[:, 101]].tolist(),
            "node_102_gap_mm": float(common[101]),
            "max_reference_site": worst + 1,
            "max_reference_gap_mm": float(common[worst]),
            "max_all_site_xz_m": xyz[grid[0, np.argmax(full)], AXES].tolist(),
            "max_all_gap_mm": float(full.max()),
            "max_displacement_mm": float(np.max(np.linalg.norm(u, axis=1)) * 1000),
        }
        print(
            divisions,
            order,
            results[order]["max_reference_site"],
            common[worst],
            common[101],
            flush=True,
        )
    return results


def check(expected, observed):
    if isinstance(expected, dict):
        require(expected.keys() == observed.keys(), "different cases")
        for k in expected:
            check(expected[k], observed[k])
    elif isinstance(expected, float):
        require(
            np.isclose(expected, observed, atol=1e-11, rtol=1e-8),
            "different elastic response",
        )
    else:
        require(expected == observed, "different node or layout")


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--output", type=Path, default=OUT)
    cli.add_argument("--check", action="store_true")
    args = cli.parse_args()
    ref = load_reference(REFERENCE)
    data = {
        "model": "elastic_only",
        "plastic_verdict": None,
        "levels": {str(n): audit(n, ref) for n in (1, 2)},
    }
    if args.check:
        check(load(args.output), data)
    else:
        with args.output.open("x", encoding="utf8", newline="\n") as out:
            print(json.dumps(data, indent=2, allow_nan=False), file=out)
