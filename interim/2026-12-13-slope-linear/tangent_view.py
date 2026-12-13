"""Aggregate the contributions through one metre of thickness, retaining every tetrahedron."""

import argparse
import json
import math
from pathlib import Path

import late_switch
import numpy as np
from compare import load, require
from experiment import HERE, replay
from recheck_audit import write
from tangent_audit import inspect, split

DATA = HERE / "tangent-map"


def triangles(mesh, data):
    xyz = np.asarray(mesh["nodes"])
    cells = np.asarray(mesh["tetrahedra"])
    require(
        xyz.shape == (9963, 3)
        and cells.shape == (4800, 4)
        and np.array_equal(cells, np.asarray(mesh["tetrahedra10"])[:, :4])
        and np.isin(xyz[cells, 1], [0, 1]).all(),
        "unexpected slope extrusion",
    )
    sections = [tuple(sorted(set(map(tuple, xyz[row][:, [0, 2]])))) for row in cells]
    require(
        len(set(sections)) == 1600
        and all(
            len(t) == 3 and t == sections[i // 3 * 3] for i, t in enumerate(sections)
        ),
        "projection mismatch",
    )
    tri = np.asarray(sections[::3])
    sides = tri[:, 1:] - tri[:, :1]
    area = abs(np.linalg.det(sides)) / 2
    volume = data["volume"].reshape(-1, 81).sum(axis=1)
    require(np.allclose(area, volume, atol=1e-13, rtol=1e-12), "volume mismatch")
    points = data["position"].reshape(-1, 81, 3)
    local = (points[:, :, [0, 2]] - tri[:, :1]) @ np.linalg.inv(sides)
    require(
        np.all((points[:, :, 1] >= 0) & (points[:, :, 1] <= 1))
        and local.min() > -1e-11
        and local.sum(axis=2).max() < 1 + 1e-11,
        "point outside projection",
    )
    return tri


def aggregate(mesh, data, report):
    tri = triangles(mesh, data)
    paths = data["states"]["path"]
    delta = np.diff(data["states"]["tensor"], axis=1)[:, 0, :]
    changed = split(data)["history_changed"]
    rows = []
    for i, coords in enumerate(tri):
        block = slice(81 * i, 81 * (i + 1))
        terms = delta[block, 0]
        p = block.start + int(np.argmax(abs(terms)))
        rows.append(
            {
                "xz": coords.round(10).flatten().tolist(),
                "first": 3 * i,
                "delta": math.fsum(terms),
                "changed": int(changed[block].sum()),
                "width": math.fsum(delta[block, 2] - terms),
                "peak": p,
                "peak_delta": float(delta[p, 0]),
                "xyz": data["position"][p].tolist(),
                "path": paths[p].tolist(),
            }
        )
    groups = report["groups"]
    require(
        abs(math.fsum(r["delta"] for r in rows) - groups["all"]["sum_kn_m"]) < 1e-12
        and sum(r["changed"] for r in rows) == groups["history_changed"]["count"]
        and max(rows, key=lambda r: abs(r["peak_delta"]))["peak"]
        == report["top"][0]["point"],
        "aggregate mismatch",
    )
    return rows


def generate(build, run, out, verify):
    report, data, _, _ = inspect(build, run)
    require(
        json.loads(json.dumps(report)) == load(out / "summary.json"),
        "wrong aggregated result",
    )
    path = build / "mesh.json"
    require(
        replay.sha(path) == late_switch.REFERENCE["files_sha256"]["mesh.json"],
        "mesh changed",
    )
    rows = aggregate(load(path), data, report)
    template = (HERE / "tangent_view.html").read_text(encoding="utf8")
    require(template.count("__ROWS__") == 1, "unexpected template")
    payload = json.dumps(rows, separators=(",", ":"), allow_nan=False)
    write(out / "index.html", template.replace("__ROWS__", payload).encode(), verify)
    for name in ("delta", "changed", "width"):
        row = max(rows, key=lambda r: abs(r[name]))
        print(name, row["first"], row[name])


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for key in ("build", "run", "out"):
        parser.add_argument(key, type=Path)
    parser.add_argument("--check", action="store_true")
    args = parser.parse_args()
    generate(args.build, args.run, args.out, args.check)
