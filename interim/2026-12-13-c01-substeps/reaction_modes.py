"""Resolve each C-01 recontact reaction difference by support and resultant."""

import argparse
import json
import math
from pathlib import Path

import numpy as np
from reaction import (
    GRID,
    MESH,
    evaluate,
    observed,
    partition,
    phases,
    read,
    series,
    sha,
)
from route_report import HASHES, HERE, PATHS, bundle, require, source

RESULT = HERE / "reaction-modes.json"


def split_face(delta, xyz):
    """Project using the Euclidean inner product used for nodal reaction differences."""
    require(
        delta.shape[-2:] == xyz.shape
        and xyz.shape == (9, 3)
        and np.isfinite(xyz).all(),
        "invalid face geometry",
    )
    r = xyz - xyz.mean(axis=0)
    J = np.eye(3) * np.sum(r * r) - r.T @ r
    require(np.linalg.cond(J) < 1e8, "degenerate face")
    uniform = np.broadcast_to(delta.mean(axis=-2, keepdims=True), delta.shape)
    tau = np.cross(r, delta).sum(axis=-2)
    omega = np.linalg.solve(J, tau.reshape(-1, 3).T).T.reshape(tau.shape)
    couple = np.cross(omega[..., None, :], r)
    remainder = delta - uniform - couple
    scale = np.linalg.norm(delta, axis=(-1, -2))
    for field in (couple, remainder):
        require(
            np.all(np.linalg.norm(field.sum(axis=-2), axis=-1) <= 1e-12 * scale),
            "nonzero resultant",
        )
    require(
        np.all(
            np.linalg.norm(np.cross(r, remainder).sum(axis=-2), axis=-1)
            <= 1e-12 * scale * np.linalg.norm(r)
        ),
        "nonzero moment",
    )
    return uniform, couple, remainder


def components(values, mesh):
    xyz = np.asarray(mesh["nodes"])
    require(
        xyz.shape == (54, 3)
        and values.shape == (2, GRID, 54, 3)
        and np.isfinite(values).all(),
        "invalid reaction array",
    )
    used = set()
    fields = {}
    for label in ("top", "bottom"):
        ids = mesh["node_sets"][label]
        require(
            len(set(ids)) == len(ids) == 9
            and min(ids) >= 0
            and max(ids) < 54
            and not used.intersection(ids),
            "invalid face IDs",
        )
        used.update(ids)
        surface = split_face(values[:, :, ids], xyz[ids])
        for key, field in zip(("uniform", "moment", "remainder"), surface, strict=True):
            fields[label + "_" + key] = field
    fields["other"] = values[:, :, sorted(set(range(54)) - used)]

    def gram(v):
        return np.einsum("atij,btij->tab", v, v)

    original = gram(values)
    rebuilt = sum(gram(field) for field in fields.values())
    scale = np.sqrt(original[:, 0, 0] * original[:, 1, 1])
    for i in (0, 1):
        require(
            np.allclose(rebuilt[:, i, i], original[:, i, i], rtol=1e-12, atol=0),
            "different squared norm",
        )
    require(
        np.all(abs(rebuilt[:, 0, 1] - original[:, 0, 1]) <= 1e-12 * scale),
        "different inner product",
    )
    return fields


def metric(pair):
    # Keeping delta1 and delta2 separate avoids canceling a small difference again.
    coarse, fine = pair
    return observed(coarse, np.zeros_like(fine), -fine)


def describe(pair, times):
    data = metric(pair)
    energy = (pair**2).sum(axis=tuple(range(2, pair.ndim)))
    data["margin_kn2"] = float(energy[0].sum() - energy[1].sum())
    data["phases"] = {}
    for key, mask in times.items():
        a, b = energy[:, mask].sum(axis=1)
        data["phases"][key] = {
            "coarse_kn2": float(a),
            "fine_kn2": float(b),
            "margin_kn2": float(a - b),
        }
    return data


def analyze(values, status, mesh, archived):
    split = phases(status)
    old = evaluate(values, split, archived)
    delta = values[:-1, 1:] - values[1:, 1:]
    fields = components(delta, mesh)
    times = {k: np.arange(GRID + 1)[s] - 1 for k, s in partition(split).items()}
    rows = {k: describe(v, times) for k, v in fields.items()}
    total = describe(delta, times)
    for phase, amount in old["coarse_minus_fine_kn2"].items():
        parts = sum(row["phases"][phase]["margin_kn2"] for row in rows.values())
        scale = sum(
            row["phases"][phase][k]
            for row in rows.values()
            for k in ("coarse_kn2", "fine_kn2")
        )
        require(abs(parts - amount) <= 1e-12 * scale, "different phase norm")
    top = delta[:, :, mesh["node_sets"]["top"]].sum(axis=2)
    combined = describe(top, times)
    for name in ("coarse_norm", "fine_norm"):
        require(
            math.isclose(combined[name], 3 * rows["top_uniform"][name], rel_tol=1e-12),
            "inconsistent top force",
        )
    axes = {axis: describe(top[:, :, j, None], times) for j, axis in enumerate("xyz")}
    return {
        "transition": split,
        "all": total,
        "components": rows,
        "top_resultant": combined,
        "top_axis": axes,
    }


def measure(work):
    inputs = bundle()
    mesh = read(MESH)
    results = {}
    for route, (name, _) in PATHS.items():
        file = HERE / name
        require(sha(file) == HASHES[route], "different source report")
        report = read(file)
        states, forces = series(
            work,
            report,
            lambda base, n, key=route: source(base, key, n),
            lambda n, key=route: json.loads(inputs[f"{key}-n{n}.json"]),
        )
        if route == "original":
            saved = states, forces
        if route == "alternate":
            require(
                np.array_equal(saved[0], states) and np.array_equal(saved[1], forces),
                "unmatched shared path",
            )
        results[route] = analyze(
            forces, states, mesh, report["fields"]["reaction"]["by_stage"]["recontact"]
        )
    require(results["original"] == results["alternate"], "different common metrics")
    return {"reports_sha256": HASHES, "mesh_sha256": sha(MESH), "routes": results}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("work", type=Path)
    parser.add_argument("--check", action="store_true")
    args = parser.parse_args()
    data = measure(args.work)
    if args.check:
        require(read(RESULT) == data, "different decomposition")
    else:
        with RESULT.open("x", encoding="utf8", newline="\n") as stream:
            print(json.dumps(data, indent=2, allow_nan=False), file=stream)
