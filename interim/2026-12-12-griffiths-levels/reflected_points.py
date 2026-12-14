"""Check reflected physical coordinates, quadrature weights and state symmetries."""

import argparse
import json
from pathlib import Path

import numpy as np
from audit_level import HERE, MIRROR, PAIRED, PRISMS, two_layer_files
from audit_managed import require
from five_depth import geometry, history, improvement, match
from secant_path import read
from slope_section import point_fields, quadrature

OUT = HERE / "reflected-points.json"
REVERSE_Z = np.arange(27).reshape(9, 3)[:, ::-1].ravel()
TENSOR_SIGNS = np.array([1, 1, 1, -1, -1, 1])


def flipped(points):
    mirrored = points.copy()
    mirrored[..., 1] = 1 - mirrored[..., 1]
    return mirrored


def nearest(points):
    require(
        points.ndim == 3
        and points.shape[1:] == (27, 3)
        and len(points) % 2 == 0
        and np.isfinite(points).all(),
        "invalid positions",
    )
    a, b = np.split(points, 2)
    delta = flipped(a)[:, :, None, :] - b[:, None, :, :]
    distances = np.linalg.norm(delta, axis=-1)
    nearest = distances.min(axis=2)
    return {
        "coincident": int((nearest <= 1e-11).sum()),
        "total": nearest.size,
        "max_distance_m": float(nearest.max()),
        "mean_distance_m": float(nearest.mean()),
    }


def paired_errors(points, weights):
    low, high = np.split(points, 2)
    a, b = np.split(weights, 2)
    x = float(np.linalg.norm(flipped(low) - high[:, REVERSE_Z], axis=2).max())
    w = float(np.max(np.abs(a - b[:, REVERSE_Z]) / a))
    require(
        np.isfinite([x, w]).all() and x <= 1e-11 and w <= 1e-11 and np.all(weights > 0),
        "different reflected points or weights",
    )
    return {"max_position_m": x, "max_weight_ratio": w}


def discrepancy(values, signs=1):
    a, b = np.split(values, 2)
    delta = a * signs - b[:, REVERSE_Z]
    magnitude = np.abs(delta)
    require(np.isfinite(magnitude).all(), "non-finite field")
    return float(magnitude.max())


def material_errors(state):
    """Only compare individual states at verified coincident integration points."""
    materials, equivalent = point_fields(state, 2400)
    stress = np.array(
        [m["effective_stress_compression_positive_kpa"] for m in materials], float
    ).reshape(2400, 27, 6)
    work = np.array([m["plastic_work_kpa"] for m in materials], float).reshape(2400, 27)
    category = np.array([m["last_return"] for m in materials], object).reshape(2400, 27)
    return {
        "max_stress_component_kpa": discrepancy(stress, TENSOR_SIGNS),
        "max_equivalent_plastic_strain": discrepancy(equivalent),
        "max_work_kpa": discrepancy(work),
        "return_mismatches": int(
            np.count_nonzero(category[:1200] != category[1200:, REVERSE_Z])
        ),
        "plastic_points": int((equivalent > 0).sum()),
    }


def point_record(run, tag, mesh):
    xyz = np.asarray(mesh["nodes"])
    corners = xyz[np.asarray(mesh["tetrahedra"])]
    volumes = np.linalg.det(corners[:, 1:] - corners[:, :1]) / 6
    weights = quadrature(run["integration_points"], volumes, corners)
    points = np.asarray(
        [p["position_m"] for p in run["integration_points"]], float
    ).reshape(2400, 27, 3)
    info = nearest(points)
    if tag == PAIRED:
        info.update(paired_errors(points, weights))
        require(info["coincident"] == info["total"], "unpaired material points")
    return info


def series(folder, tag, layout, through, complete):
    mesh = json.loads(two_layer_files(tag)["mesh.json"])
    records = []

    def inspect_state(run):
        info = point_record(run, tag, mesh)
        require(not records or info == records[0], "changed integration coordinates")
        records.append(info)
        if tag == PAIRED:
            return material_errors(run["geostatic"]["last_committed"])
        return None

    result = history(
        tag,
        folder,
        folder.with_name(folder.name + "-snapshots"),
        through,
        complete,
        layout,
        inspect_state,
    )
    result.update(mesh_sha256=PRISMS[tag], points=records[0])
    return result


def analyze(mirror, paired, through, complete=False):
    require(through >= 1, "missing checkpoints")
    layout = geometry()
    cases = [
        series(folder, tag, layout, through, complete)
        for folder, tag in ((mirror, MIRROR), (paired, PAIRED))
    ]
    rows = match(cases, (MIRROR, PAIRED))
    for case in cases:
        for frame in case["frames"]:
            del frame["meters"]
    return {
        "mirror": cases[0],
        "paired": cases[1],
        "common": rows,
        "improvement": improvement(cases),
        "complete": complete,
    }


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    for arg in ("mirror", "paired"):
        cli.add_argument(arg, type=Path)
    cli.add_argument("--through", type=int, required=True)
    cli.add_argument("--check", action="store_true")
    cli.add_argument("--final", action="store_true")
    cli.add_argument("--output", type=Path, default=OUT)
    args = cli.parse_args()
    report = analyze(args.mirror, args.paired, args.through, args.final)
    if args.check:
        require(read(args.output) == report, "different quadrature comparison")
    else:
        with args.output.open("x", encoding="utf8", newline="\n") as stream:
            print(json.dumps(report, indent=2, allow_nan=False), file=stream)
    print(report["common"])
