"""Audit a fine front checkpoint, reflect it and reassemble the independent full residual."""

import argparse
import hashlib
import json
from pathlib import Path

import numpy as np
from audit_level import REFERENCE, comparison, sha
from audit_managed import require
from capture_depth import checked_generation
from fine_half import FINE_MESH, encode, geometry, validate
from five_depth import peak
from half_force import Assembly, mapping, reflect
from half_path import audit_half, frame
from secant_path import read, read_snapshot
from slope_section import read_failed, read_final


def positions(mesh):
    ref = comparison.load_reference(REFERENCE)
    points = comparison.sample_nodes(mesh, ref)
    xyz = np.array(mesh["nodes"])
    rows = []
    for y in np.arange(5) / 4:
        ids = np.flatnonzero(xyz[:, 1] == y)
        rows.append(ids[np.lexsort((xyz[ids, 2], xyz[ids, 0]))])
    grid = np.stack(rows)
    require(
        grid.shape == (5, 3321)
        and np.array_equal(np.sort(grid.ravel()), np.arange(len(xyz)))
        and np.all(xyz[grid][:, :, [0, 2]] == xyz[grid[0]][:, [0, 2]]),
        "mismatched depth coordinates",
    )
    order = {node: i for i, node in enumerate(grid[0])}
    sites = np.array([order[node] for node in points[comparison.DEPTHS[0]]])
    require(
        np.array_equal(grid[::2, sites], [points[y] for y in comparison.DEPTHS]),
        "wrong reference nodes",
    )
    return ref, grid, sites, xyz[grid[0]][:, [0, 2]]


def spread(mesh, field, with_reference=False):
    return depth_metrics(mesh, field, with_reference, reflected=True)


def depth_metrics(mesh, field, with_reference, *, reflected):
    """Use all five actual planes, requiring mirror equality only for a reflection."""
    ref, grid, sites, xz = positions(mesh)
    require(
        field.shape == (len(mesh["nodes"]), 3)
        and np.isfinite(field).all()
        and np.all(field[:, 1] == 0),
        "invalid plane strain field",
    )
    values = field[grid][:, :, [0, 2]]
    if reflected:
        require(np.array_equal(values, values[::-1]), "wrong reflected field")
    index = {site: i + 1 for i, site in enumerate(sites)}

    def describe(planes, subset):
        maximum = peak(values, planes, subset)
        site = maximum.pop("site")
        return {**maximum, "xz_m": xz[site].tolist(), "reference_node": index.get(site)}

    three = describe([0, 2, 4], sites)
    five = describe(range(5), sites)
    all_five = describe(range(5), np.arange(3321))
    require(three["gap_mm"] <= five["gap_mm"] <= all_five["gap_mm"], "missing extremum")
    trial = None
    if with_reference:
        fields = dict(zip(comparison.DEPTHS, values[::2, sites], strict=True))
        trial = comparison.displacement_metrics(ref["displacement_xz_m"], fields)
        scale = np.linalg.norm(ref["displacement_xz_m"], axis=1).max()
        require(
            np.isclose(
                three["gap_mm"] / 1000 / scale,
                trial["depth_displacement_variation_over_max"],
                rtol=1e-12,
                atol=1e-15,
            ),
            "different depth metric",
        )
    return {
        "reference_three": three,
        "reference_five": five,
        "all_five": all_five,
        "node_102_xz_mm": (values[:, sites[101]] * 1000).tolist(),
        (
            "reflected_diagnostic_only" if reflected else "full_displacement_metrics"
        ): trial,
    }


def analyze(job, generation, solver=None):
    require(__debug__, "assertions required")
    job = job.resolve(strict=True)
    meta = validate(job, FINE_MESH)
    half, full = geometry()
    ground = read(job / "inputs/ground.json")
    front = Assembly(half, ground)
    paired = Assembly(full, ground)
    layers = mapping(front, paired)
    if generation is None:
        status = read(job / "status.json")
        require(status["state"] in ("failed", "succeeded"), "job still in progress")
        reader = read_final if status["state"] == "succeeded" else read_failed
        rec, run = reader(job, meta)
    else:
        require(generation > 0, "invalid generation")
        folder = job.with_name(job.name + "-snapshots") / f"generation-{generation}"
        require(read(folder / "job.json") == meta, "different source job")
        rec, run = read_snapshot(folder, meta)
        require(rec["generation"] == generation, "wrong checkpoint number")
        checked_generation(run, generation)
        require(not run["geostatic"]["complete"], "use terminal output after hold")
    summary, fields = frame(front, run, rec, [], meta["binding"]["identity"])
    del run
    projection = reflect(fields, layers)
    balance = paired.equilibrium(projection, summary["progress"])
    audit = None
    if rec["generation"] == "final":
        audit = audit_half(job, meta, solver, rec)
    values = spread(
        full, projection["u"], audit is not None and balance["force_passed"]
    )
    require(validate(job, FINE_MESH) == meta, "different job after audit")
    if generation is None:
        require(
            read(job / "status.json") == status
            and sha(job / status["artifact"]) == rec["result_sha256"],
            "changed terminal state",
        )
    return {
        "job_id": meta["job_id"],
        "front_mesh_sha256": FINE_MESH,
        "reflected_mesh_sha256": hashlib.sha256(encode(full)).hexdigest(),
        "front": summary,
        "front_verification": audit,
        "reflected_assembly": balance,
        **values,
        "independent_full_width_solve": False,
        "benchmark_verdict": None,
    }


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("job", type=Path)
    cli.add_argument("output", type=Path)
    mode = cli.add_mutually_exclusive_group(required=True)
    mode.add_argument("--generation", type=int)
    mode.add_argument("--terminal", action="store_true")
    cli.add_argument("--solver", type=Path)
    cli.add_argument("--check", action="store_true")
    args = cli.parse_args()
    data = analyze(args.job, args.generation, args.solver)
    if args.check:
        require(read(args.output) == data, "different fine assessment")
    else:
        with args.output.open("x", encoding="utf8", newline="\n") as stream:
            print(json.dumps(data, indent=2, allow_nan=False), file=stream)
    print(
        data["front"]["progress"], data["reflected_assembly"], data["reference_three"]
    )
