"""Prepare controlled single- and two-layer Griffiths depth diagnostics."""

import argparse
import json
import subprocess
import sys
import tempfile
from pathlib import Path

from compare import load, require
from experiment import PREVIOUS, ROOT

sys.path.insert(0, str(ROOT / "tools"))
from griffiths_half import correspondence, slab
from griffiths_prism import reflect_upper, split
from plastic_spatial_convergence import sha
from prepare_slope_h_series import GEOMETRY, slope_mesh

PIN = PREVIOUS / "secant-input.json"


def mesh_for(original, two_layer):
    if two_layer is None:
        return split(original)
    require(
        two_layer in ("straight", "mirror", "paired", "front_half"),
        "unknown two-layer mode",
    )
    geo = load(GEOMETRY)
    require(slope_mesh(geo, 1)[0] == original, "different source geometry")
    straight = slope_mesh(geo, 1, 2)[0]
    if two_layer == "front_half":
        reduced = slab(original)
        correspondence(reduced, reflect_upper(straight, pair_quadrature=True))
        return reduced
    return (
        straight
        if two_layer == "straight"
        else reflect_upper(straight, pair_quadrature=two_layer == "paired")
    )


def validate(parent, folder, solver, two_layer=None):
    pin = load(PIN)
    expected = pin["files_sha256"]
    for name in ("case.json", "ground.json", "mesh.json"):
        require(
            sha(parent / "inputs" / name) == expected[name], "changed original " + name
        )
    require(sha(parent / "job.json") == pin["binding_sha256"], "different source run")
    require(sha(solver) == pin["identity"]["solver_binary_sha256"], "different binary")
    original = load(parent / "inputs/mesh.json")
    altered = mesh_for(original, two_layer)
    require(load(folder / "inputs/mesh.json") == altered, "different new mesh")
    job = load(folder / "job.json")
    binding = job["binding"]
    require(
        binding["parent_job_id"] is None and binding["checkpoint_interval"] == 8,
        "unexpected recovery settings",
    )
    for name in ("case.json", "ground.json"):
        require(sha(folder / "inputs" / name) == expected[name], "different " + name)
    files = binding["files_sha256"]
    require(
        set(files)
        == {
            "solver/soil-fem-3d.exe",
            "inputs/mesh.json",
            "inputs/case.json",
            "inputs/ground.json",
        },
        "different job layout",
    )
    for path, digest in files.items():
        require(sha(folder / path) == digest, "job file mismatch")
    require(files["solver/soil-fem-3d.exe"] == sha(solver), "wrong solver")
    count = (
        None
        if two_layer
        else sum(
            1
            for a, b in zip(
                original["tetrahedra"][::3], altered["tetrahedra"][::3], strict=True
            )
            if a[3] != b[3]
        )
    )
    return {
        "job_id": job["job_id"],
        "original_job_id": pin["job_id"],
        "binding_sha256": sha(folder / "job.json"),
        "files_sha256": files,
        "elements": len(altered["tetrahedra"]),
        "nodes": len(altered["nodes"]),
        "different_front_apex": count,
        "order": "front_half"
        if two_layer == "front_half"
        else ("x_then_z" if two_layer is None else "two_layer_" + two_layer),
    }


def prepare(parent, folder, solver, two_layer=None):
    require(not folder.exists(), "fresh destination required")
    source = parent / "inputs"
    pin = load(PIN)
    require(sha(solver) == pin["identity"]["solver_binary_sha256"], "wrong solver")
    for name in ("case.json", "ground.json", "mesh.json"):
        require(sha(source / name) == pin["files_sha256"][name], "wrong source " + name)
    mesh = mesh_for(load(source / "mesh.json"), two_layer)
    with tempfile.TemporaryDirectory() as tmp:
        path = Path(tmp) / "mesh.json"
        path.write_bytes(json.dumps(mesh, indent=2, allow_nan=False).encode())
        subprocess.run(
            [
                solver,
                "prepare-durable-stages-job",
                path,
                source / "ground.json",
                source / "case.json",
                "8",
                folder,
            ],
            check=True,
        )
    return validate(parent, folder, solver, two_layer)


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    for arg in ("parent", "folder", "solver", "receipt"):
        cli.add_argument(arg, type=Path)
    cli.add_argument("--check", action="store_true")
    mode = cli.add_mutually_exclusive_group()
    mode.add_argument("--two-layer", choices=("straight", "mirror", "paired"))
    mode.add_argument(
        "--front-half", action="store_const", const="front_half", dest="two_layer"
    )
    args = cli.parse_args()
    values = (
        args.parent.resolve(),
        args.folder.resolve(),
        args.solver.resolve(),
        args.two_layer,
    )
    if args.check:
        require(validate(*values) == load(args.receipt), "different input record")
    else:
        require(not args.receipt.exists(), "fresh receipt required")
        receipt = prepare(*values)
        with args.receipt.open("x", encoding="utf8", newline="\n") as out:
            print(json.dumps(receipt, indent=2, allow_nan=False), file=out)
        print(receipt["elements"], receipt["nodes"], receipt["order"])
