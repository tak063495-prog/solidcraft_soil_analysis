"""Draw the retained Newton candidates on the physical Y = 0.5 m cross section."""

import argparse
import gzip
import json
import math
from pathlib import Path

import late_switch
import numpy as np
from compare import load, require
from experiment import HERE, replay
from recheck_audit import write

DATA = HERE / "step-directions"


def section(mesh, nodes):
    xyz = np.asarray(mesh["nodes"])
    conn = np.asarray(mesh["tetrahedra10"])
    require(
        xyz.shape == (9963, 3)
        and conn.shape == (4800, 10)
        and np.array_equal(conn[:, :4], mesh["tetrahedra"])
        and np.isin(xyz[conn[:, :4], 1], [0.0, 1.0]).all(),
        "wrong Tet10 extrusion",
    )
    ids = np.flatnonzero(xyz[:, 1] == 0.5)
    require(
        len(ids) == 3321
        and np.array_equal(nodes, np.column_stack((ids, xyz[ids][:, [0, 2]]))),
        "different section nodes",
    )
    indices = np.full(len(xyz), -1)
    indices[ids] = np.arange(len(ids))
    xy = xyz[ids][:, [0, 2]]
    faces = []
    areas = []
    for row in indices[conn]:
        sel = row[row >= 0]
        require(len(sel) in (3, 4) and len(np.unique(sel)) == len(sel), "invalid cut")
        center = xy[sel].mean(axis=0)
        delta = xy[sel] - center
        ordered = sel[np.argsort(np.arctan2(delta[:, 1], delta[:, 0]))]
        x, z = (xy[ordered] - center).T
        area = (x @ np.roll(z, -1) - z @ np.roll(x, -1)) / 2
        require(area > 0, "empty cut")
        areas.append(float(area))
        faces.append(ordered.tolist())
    require(
        math.isclose(math.fsum(areas), 220.0, rel_tol=1e-13)
        and {i for row in faces for i in row} == set(range(len(ids))),
        "incomplete section",
    )
    return faces


def render(mesh_file):
    require(
        replay.sha(mesh_file) == late_switch.REFERENCE["files_sha256"]["mesh.json"],
        "wrong mesh",
    )
    data = json.loads(gzip.decompress((DATA / "surface.json.gz").read_bytes()))
    summary = load(DATA / "directions.json")
    require(
        data["rows"] == summary["rows"] and len(data["frames"]) == 4,
        "unexpected records",
    )
    data["faces"] = section(load(mesh_file), data["nodes"])
    for frame in data["frames"]:
        row = data["rows"][frame["key"]]
        u = np.asarray(frame["u"])
        idx = np.linalg.norm(u, axis=1).argmax()
        require(
            u.shape == (3321, 2)
            and np.isfinite(u).all()
            and data["nodes"][idx][0] == row["max_node"]
            and np.array_equal(u[idx], np.array(row["peak_vector_m"])[[0, 2]]),
            "different peak",
        )
    template = (HERE / "correction.html.in").read_bytes()
    payload = (
        json.dumps(data, allow_nan=False, separators=(",", ":"))
        .replace("<", "\\u003c")
        .encode()
    )
    require(template.count(b"__DATA__") == 1, "wrong template")
    return template.replace(b"__DATA__", payload)


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("mesh", type=Path)
    cli.add_argument("--check", action="store_true")
    args = cli.parse_args()
    write(DATA / "index.html", render(args.mesh), args.check)
