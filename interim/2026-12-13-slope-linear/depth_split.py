"""Change only the direction of diagonals on the depth faces of a Griffiths mesh."""

import argparse
import json
import subprocess
import sys
import tempfile
from pathlib import Path

import numpy as np
from compare import load, require
from experiment import PREVIOUS, ROOT

sys.path.insert(0, str(ROOT / "tools"))
from plastic_spatial_convergence import EDGES, sha

PIN = PREVIOUS / "secant-input.json"


def split(mesh, order="x"):
    """Retain each triangle and all existing node numbers, including edge nodes."""
    require(order in ("original", "reverse", "x"), "unknown prism order")
    xyz = np.asarray(mesh["nodes"], float)
    cells = np.asarray(mesh["tetrahedra"], int)
    old = np.asarray(mesh["tetrahedra10"], int)
    require(
        len(cells) % 3 == 0
        and np.array_equal(cells, old[:, :4])
        and mesh["quadrature_order"] == 3,
        "unexpected Tet10 connectivity",
    )
    count = (cells.max() + 1) // 2
    bottom, top = xyz[:count], xyz[count : 2 * count]
    require(
        np.all(bottom[:, 1] == 0) and np.array_equal(top, bottom + [0, 1, 0]),
        "expected one prismatic layer",
    )
    ids = {tuple(np.round(p, 12)): i for i, p in enumerate(xyz)}
    require(len(ids) == len(xyz), "duplicate mesh nodes")
    corners = cells.reshape(-1, 3, 4)
    abc = np.sort(corners[:, 0, :], axis=1)[:, :3]
    require(np.all(abc < count), "missing front face")

    def build(triangles):
        a, b, c = triangles.T
        raw = np.stack(
            [
                np.column_stack(tet)
                for tet in (
                    (a, b, c, c + count),
                    (a, b, b + count, c + count),
                    (a, a + count, b + count, c + count),
                )
            ],
            axis=1,
        ).reshape(-1, 4)
        vertices = xyz[raw]
        determinant = np.linalg.det(vertices[:, 1:] - vertices[:, :1])
        require(np.all(abs(determinant) > 1e-12), "degenerate tetrahedron")
        flip = determinant < 0
        raw[flip, 1], raw[flip, 2] = raw[flip, 2], raw[flip, 1]
        middle = []
        for i, j in EDGES:
            centers = (xyz[raw[:, i]] + xyz[raw[:, j]]) / 2
            middle.append([ids[tuple(p)] for p in np.round(centers, 12)])
        return np.column_stack([raw, *middle]), abs(determinant)

    rebuilt, volumes = build(abc)
    require(np.array_equal(rebuilt, old), "unexpected parent split")
    if order == "original":
        return mesh
    if order == "reverse":
        triangles = abc[:, ::-1]
    else:
        # A global ordering gives both neighbors the same face diagonal.
        rank = np.argsort(np.lexsort((bottom[:, 2], bottom[:, 0])))
        triangles = np.take_along_axis(abc, np.argsort(rank[abc], axis=1), axis=1)
    new, changed = build(triangles)
    require(np.allclose(volumes, changed, rtol=1e-12, atol=0), "changed element volume")
    require(np.array_equal(np.unique(new), np.arange(len(xyz))), "unused nodes")
    # Every edge has one midside node and no coincident but unrelated edge shares it.
    edge_ids = {}
    for tet in new:
        for k, (a, b) in enumerate(EDGES):
            key = tuple(sorted((tet[a], tet[b])))
            require(
                edge_ids.setdefault(key, tet[4 + k]) == tet[4 + k],
                "different edge nodes",
            )
    require(
        len(edge_ids) == len(xyz) - 2 * count == len(set(edge_ids.values())),
        "nonconforming faces",
    )
    return dict(mesh, tetrahedra=new[:, :4].tolist(), tetrahedra10=new.tolist())


def validate(parent, folder, solver):
    pin = load(PIN)
    expected = pin["files_sha256"]
    for name in ("case.json", "ground.json", "mesh.json"):
        require(
            sha(parent / "inputs" / name) == expected[name], "changed original " + name
        )
    require(sha(parent / "job.json") == pin["binding_sha256"], "different source run")
    require(sha(solver) == pin["identity"]["solver_binary_sha256"], "different binary")
    original = load(parent / "inputs/mesh.json")
    altered = split(original)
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
    count = sum(
        1
        for a, b in zip(
            original["tetrahedra"][::3], altered["tetrahedra"][::3], strict=True
        )
        if a[3] != b[3]
    )
    return {
        "job_id": job["job_id"],
        "original_job_id": pin["job_id"],
        "binding_sha256": sha(folder / "job.json"),
        "files_sha256": files,
        "elements": len(altered["tetrahedra"]),
        "nodes": len(altered["nodes"]),
        "different_front_apex": count,
        "order": "x_then_z",
    }


def prepare(parent, folder, solver):
    require(not folder.exists(), "fresh destination required")
    source = parent / "inputs"
    pin = load(PIN)
    require(sha(solver) == pin["identity"]["solver_binary_sha256"], "wrong solver")
    for name in ("case.json", "ground.json", "mesh.json"):
        require(sha(source / name) == pin["files_sha256"][name], "wrong source " + name)
    mesh = split(load(source / "mesh.json"))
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
    return validate(parent, folder, solver)


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    for arg in ("parent", "folder", "solver", "receipt"):
        cli.add_argument(arg, type=Path)
    cli.add_argument("--check", action="store_true")
    args = cli.parse_args()
    values = args.parent.resolve(), args.folder.resolve(), args.solver.resolve()
    if args.check:
        require(validate(*values) == load(args.receipt), "different input record")
    else:
        require(not args.receipt.exists(), "fresh receipt required")
        receipt = prepare(*values)
        with args.receipt.open("x", encoding="utf8", newline="\n") as out:
            print(json.dumps(receipt, indent=2, allow_nan=False), file=out)
        print(receipt["elements"], receipt["nodes"], receipt["different_front_apex"])
