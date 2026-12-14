"""Prepare a fresh 4,800-element slab or 9,600-element full-width r500 job."""

import argparse
import hashlib
import json
import subprocess
import tempfile
from pathlib import Path

from audit_level import GEOMETRY, comparison, sha, slope_mesh
from audit_managed import original, require
from capture_depth import FINE_MESH, FULL_MESH
from griffiths_half import correspondence, slab
from griffiths_prism import reflect_upper
from secant_path import read, verified_job

BASE_MESH = "1c3d5833c84b7bc91fc043e9ed86ffb1b5e8f6b4f6cfdd88616d267cf682c14d"
R500 = "ccf7aec2d7b098caca371040dae67b6173398482837a434e5718f314b65a3f92"
PIN = {
    "inputs/case.json": "a565f4fb5685c60e38004e0f779c44ddf25a2d6e286f0e2ce5dc72642289d9bf",
    "inputs/ground.json": "694ad792cc7e3add7a3c5014e8a232ce0327fcaf392acac5f3785fc199f94398",
    "solver/soil-fem-3d.exe": R500,
}


def encode(mesh):
    return json.dumps(mesh, indent=2, allow_nan=False).encode()


def geometry():
    geo = read(GEOMETRY)
    require(
        comparison.digest(geo) == comparison.GEOMETRY_DIGEST,
        "different reference geometry",
    )
    base, parents = slope_mesh(geo, 2)
    require(
        hashlib.sha256(encode(base)).hexdigest() == BASE_MESH, "different original mesh"
    )
    half = slab(base)
    require(hashlib.sha256(encode(half)).hexdigest() == FINE_MESH, "different slab")
    two, quads = slope_mesh(geo, 2, 2)
    paired = reflect_upper(two, pair_quadrature=True)
    require(
        hashlib.sha256(encode(paired)).hexdigest() == FULL_MESH, "different full mesh"
    )
    layers = correspondence(half, paired)
    require(
        quads == parents * 2
        and layers.shape == (2, 9963)
        and len(paired["nodes"]) == 16605,
        "missing front and back pair",
    )
    return half, paired


def validate(job, mesh_hash):
    expected = PIN | {"inputs/mesh.json": mesh_hash}
    binding, status = original(job)
    require(binding["files_sha256"] == expected, "different fine model or solver")
    manifest = verified_job((job / "job.json").read_bytes(), mesh_hash)
    require(
        manifest["job_id"] == status["job_id"] and manifest["binding"] == binding,
        "job identity mismatch",
    )
    return manifest


def receipt(folder, base_id, paired, *, full=False):
    manifest = validate(folder, FULL_MESH if full else FINE_MESH)
    require(
        manifest["binding"]["checkpoint_interval"] == 8, "wrong checkpoint interval"
    )
    return {
        "job_id": manifest["job_id"],
        "original_job_id": base_id,
        "binding_sha256": sha(folder / "job.json"),
        "files_sha256": manifest["binding"]["files_sha256"],
        "order": "fine_full_paired" if full else "fine_front_half",
        "nodes": 16605 if full else 9963,
        "elements": 9600 if full else 4800,
        "paired_diagnostic_mesh_sha256": hashlib.sha256(encode(paired)).hexdigest(),
        "benchmark_verdict": None,
    }


def prepare(parent, folder, solver, out, check, *, full=False):
    source = validate(parent, BASE_MESH)
    require(sha(solver) == R500, "different r500 executable")
    half, paired = geometry()
    if not check:
        require(not folder.exists() and not out.exists(), "fresh paths required")
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp) / "mesh.json"
            path.write_bytes(encode(paired if full else half))
            inputs = parent / "inputs"
            subprocess.run(
                [
                    solver,
                    "prepare-durable-stages-job",
                    path,
                    inputs / "ground.json",
                    inputs / "case.json",
                    "8",
                    folder,
                ],
                check=True,
            )
    data = receipt(folder, source["job_id"], paired, full=full)
    require(
        sha(solver) == R500 and validate(parent, BASE_MESH) == source, "changed source"
    )
    if check:
        require(read(out) == data, "different receipt")
    else:
        with out.open("x", encoding="utf8", newline="\n") as f:
            print(json.dumps(data, indent=2, allow_nan=False), file=f)
    return data


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    for name in ("original", "job", "solver", "receipt"):
        cli.add_argument(name, type=Path)
    cli.add_argument("--check", action="store_true")
    cli.add_argument(
        "--full",
        action="store_true",
        help="solve both layers independently of the half-width result",
    )
    args = cli.parse_args()
    print(
        prepare(
            args.original.resolve(strict=True),
            args.job.resolve(),
            args.solver.resolve(strict=True),
            args.receipt,
            args.check,
            full=args.full,
        )["job_id"]
    )
