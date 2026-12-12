"""Check every sampled vector independently using VTU coordinates and polynomial fits."""

import argparse
import csv
import json
from collections import Counter
from pathlib import Path

import meshio
import numpy as np


def require(ok, reason):
    if not ok:
        raise ValueError(reason)


def basis(point, degree):
    x, y, z = point
    terms = [1, x, y, z]
    if degree == 2:
        terms += [x * x, x * y, x * z, y * y, y * z, z * z]
    return terms


def coefficients(nodes, fields):
    center = nodes.mean(axis=0)
    degree = {4: 1, 10: 2}[len(nodes)]
    matrix = np.array([basis(n - center, degree) for n in nodes])
    fit = np.linalg.solve(matrix, fields)
    return lambda p: np.asarray(basis(p - center, degree)) @ fit


def containing(nodes, points):
    homogeneous = np.column_stack([np.ones(4), nodes[:4]])
    rhs = np.column_stack([np.ones(len(points)), points])
    return np.flatnonzero(
        np.min(np.linalg.solve(homogeneous.T, rhs.T), axis=0) >= -1e-10
    )


def read(path):
    return json.loads(path.read_bytes())


def check(job, folder):
    settings = read(folder / "profile.json")["line"]
    with (folder / "profile.csv").open(encoding="utf-8", newline="") as f:
        rows = list(csv.reader(f))
    require(len(rows.pop(0)) == 18, "column count")
    count = settings["segments"]
    start, end = np.array(settings["start"]), np.array(settings["end"])
    xyz = np.array([((count - i) * start + i * end) / count for i in range(count + 1)])
    stats = Counter()
    original = read(
        job / "ground/mesh.json"
        if (job / "ground/mesh.json").exists()
        else job / "mesh.json"
    )
    positions = np.array(original["nodes"])
    cells = original.get("tetrahedra10") or original["tetrahedra"]
    included = set()
    for cell, reg in zip(cells, original["region_ids"], strict=True):
        if settings["region"] in (None, reg):
            included.update(containing(positions[cell], xyz))
    frames = read(job / "stage-results.json")["frames"]
    require(len(rows) == len(frames) * (count + 1), "number of samples")
    max_error = 0.0
    for i, frame in enumerate(frames):
        m = meshio.read(job / f"results/stage-{i:03}.vtu")
        p = m.point_data
        nodal = np.array(frame["state"]["displacement_m"])[
            p["original_node_id"].astype(int).ravel()
        ]
        all_fields = (
            np.column_stack(
                [p["displacement_m"], nodal, p["stage_displacement_increment_m"]]
            )
            * 1000
        )
        if "total_displacement_from_seed_m" in p:
            np.testing.assert_allclose(
                p["total_displacement_from_seed_m"], nodal, rtol=1e-14, atol=1e-16
            )
        active = {}
        for block, elems, ids in zip(
            m.cells,
            m.cell_data["original_element_id"],
            m.cell_data["region_id"],
            strict=True,
        ):
            for connectivity, elem, reg in zip(
                block.data, elems.ravel(), ids.ravel(), strict=True
            ):
                if settings["region"] not in (None, reg):
                    continue
                corners = m.points[connectivity]
                hit = containing(corners, xyz)
                if not len(hit):
                    continue
                evaluate = coefficients(corners, all_fields[connectivity])
                for j in hit:
                    if j not in active or elem < active[j][0]:
                        active[j] = (int(elem), int(reg), evaluate(xyz[j]))
        for j, point in enumerate(xyz):
            row = rows[i * (count + 1) + j]
            require(
                len(row) == 18 and row[:2] == [str(i), str(j)], "frame or station index"
            )
            np.testing.assert_allclose(
                [float(v) for v in row[2:6]],
                [np.linalg.norm(point - start), *point],
                atol=1e-14,
                rtol=1e-14,
            )
            stats[row[6]] += 1
            if j not in active:
                require(
                    row[6] == ("inactive" if j in included else "outside")
                    and row[7:] == [""] * 11,
                    "unexpected missing station",
                )
                continue
            elem, reg, expected = active[j]
            require(row[6:9] == ["active", str(elem), str(reg)], "wrong side or owner")
            values = np.asarray(row[9:], dtype=float)
            np.testing.assert_allclose(
                values,
                expected,
                rtol=1e-12,
                atol=2e-12,
                err_msg=f"stage {i} / station {j}",
            )
            max_error = max(max_error, float(np.max(abs(values - expected))))
    return {
        "frames": len(frames),
        "stations": count + 1,
        "rows": dict(stats),
        "values": 9 * stats["active"],
        "max_abs_mm": max_error,
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("job", type=Path)
    parser.add_argument("folder", type=Path)
    args = parser.parse_args()
    print(json.dumps(check(args.job, args.folder)))
