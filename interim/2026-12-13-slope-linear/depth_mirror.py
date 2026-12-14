"""A two-layer elastic control with independent middle and quarter-depth nodes."""

import argparse
import json
from pathlib import Path

import numpy as np
from depth_elastic import (
    DEPTHS,
    GEOMETRY,
    HERE,
    REFERENCE,
    check,
    load,
    load_reference,
    peaks,
    planes,
    require,
    sample_nodes,
    slope_mesh,
    solve,
)
from griffiths_prism import reflect_upper

OUT = HERE / "depth-mirror.json"


def measure(mesh, reference, mirrored):
    depths = np.arange(5) / 4
    grid = planes(mesh, depths)
    xyz = np.asarray(mesh["nodes"])
    points = sample_nodes(mesh, reference)
    front = {i: j for j, i in enumerate(grid[0])}
    sites = grid[:, [front[i] for i in points[DEPTHS[0]]]]
    require(
        np.array_equal(sites[::2], [points[d] for d in DEPTHS]),
        "wrong comparison sites",
    )
    u, info = solve(mesh, reference["material"])
    symmetric = np.linalg.norm(u[grid] - u[grid[::-1]], axis=-1).max()
    if mirrored:
        require(symmetric < 1e-11, "broken reflection symmetry")
    full = peaks(u, grid)
    all5 = peaks(u, sites)
    standard = peaks(u, sites[::2])
    index = int(np.argmax(standard))
    require(
        np.all(all5 >= standard) and np.any(standard > 1e-8),
        "lost independent middle plane",
    )
    return {
        **info,
        "max_reflection_error_m": float(symmetric),
        "reference_three_mm": float(standard[index]),
        "reference_three_node": index + 1,
        "reference_five_mm": float(all5.max()),
        "reference_five_node": int(np.argmax(all5)) + 1,
        "all_five_mm": float(full.max()),
        "all_five_xz_m": xyz[grid[0, np.argmax(full)], [0, 2]].tolist(),
        "node_102_three_mm": float(standard[101]),
        "node_102_five_mm": float(all5[101]),
    }


def study():
    ref = load_reference(REFERENCE)
    levels = {}
    for n in (1, 2):
        parent, _ = slope_mesh(load(GEOMETRY), n, 2)
        runs = {}
        for label in ("original", "mirror"):
            mesh = parent if label == "original" else reflect_upper(parent)
            result = measure(mesh, ref, label == "mirror")
            runs[label] = result
            print(
                n,
                label,
                result["reference_three_mm"],
                result["all_five_mm"],
                flush=True,
            )
        levels[str(n)] = runs
    return {"model": "elastic_only", "plastic_verdict": None, "levels": levels}


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--output", type=Path, default=OUT)
    cli.add_argument("--check", action="store_true")
    args = cli.parse_args()
    result = study()
    if args.check:
        check(load(args.output), result)
    else:
        with args.output.open("x", encoding="utf8", newline="\n") as out:
            print(json.dumps(result, indent=2, allow_nan=False), file=out)
