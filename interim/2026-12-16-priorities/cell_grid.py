"""Nested cell families based on the same six linear tetrahedra per brick."""

import argparse
import itertools
import json
import subprocess
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
sys.path.insert(0, str(ROOT / "tools"))
sys.path.insert(0, str(HERE.parent / "2026-12-16-nc-cell"))
import cell_audit
import fem_reference as ref
import surface
from nc_cell import cell
from plastic_spatial_convergence import lift

__all__ = ["build", "cell_audit", "execute", "ref", "surface"]

LAYOUTS = ("regular", "inward", "outward")


def build(layout, level, height, *, comparison=False, layer_grid=None):
    if (
        layout not in LAYOUTS
        or level not in ((6,) if comparison else (1, 2, 3, 4))
        or (layer_grid is None and height not in (0.125, 0.1875, 0.25))
    ):
        raise ValueError("unsupported cell mesh")
    mesh, ground, case = cell(0, sparse=True, divisions=8)
    n = 2 * level
    if layer_grid is None:
        layer_grid = ((0.0, height, 0.5), (0.5, 0.75, 1.0))
    base, top = layer_grid
    if (
        len(base) != len(top)
        or len(base) < 3
        or (base[0], base[-1], top[0], top[-1]) != (0.0, 0.5, 0.5, 1.0)
        or not all(a < b for row in layer_grid for a, b in itertools.pairwise(row))
        or base[1] != height
    ):
        raise ValueError("invalid layer coordinates")
    nz = level * (len(base) - 1)
    if n == 8:
        case["settings"]["maximum_free_dofs"] = 3 * (2 * n + 1) ** 2 * (4 * nz + 1)
    elif n == 6 or (nz > n >= 4):
        case["settings"]["maximum_free_dofs"] = 14000
    nodes = []
    elements = []
    regions = []
    for block in (0, 1):
        origin = len(nodes)
        for k in range(nz + 1):
            if level == 3 and len(base) == 3 and top[1] == 0.75:
                # Preserve the exact binary64 arithmetic of the archived 2592 case.
                v = k / n
                z = (
                    0.5 + v / 2
                    if block
                    else (
                        2 * v * height
                        if v <= 0.5
                        else height + (2 * v - 1) * (0.5 - height)
                    )
                )
            else:
                levels = layer_grid[block]
                lo = min(k // level, len(levels) - 2)
                z = levels[lo] + (levels[lo + 1] - levels[lo]) * (
                    (k - lo * level) / level
                )
            for j in range(n + 1):
                for i in range(n + 1):
                    nodes.append([i / n, j / n, z])
        for k, j, i in np.ndindex(nz, n, n):
            xflip = layout != "regular" and i >= n // 2
            yflip = layout != "regular" and j >= n // 2
            zflip = layout == "outward"
            ids = [
                origin
                + i
                + (a ^ xflip)
                + (n + 1) * (j + (b ^ yflip) + (n + 1) * (k + (c ^ zflip)))
                for c, b, a in np.ndindex(2, 2, 2)
            ]
            for parent in mesh["tetrahedra"][:6]:
                t = [ids[l] for l in parent]
                if xflip ^ yflip ^ zflip:
                    t[1], t[2] = t[2], t[1]
                elements.append(t)
                regions.append(block + 1)
    mesh.update(
        nodes=nodes, tetrahedra=elements, region_ids=regions, material_ids=list(regions)
    )
    mesh, _ = lift(mesh, [[0.0, 0.0, 0.0]] * len(nodes))
    xyz = np.asarray(mesh["nodes"])
    sets = mesh["node_sets"]
    for name, axis, value in (
        ("xmin", 0, 0),
        ("xmax", 0, 1),
        ("ymin", 1, 0),
        ("ymax", 1, 1),
        ("bottom", 2, 0),
        ("top", 2, 1),
    ):
        sets[name] = np.flatnonzero(xyz[:, axis] == value).tolist()
    sets["all"] = list(range(len(xyz)))
    fs = {name: [] for name in mesh["face_sets"]}
    for key, owners in ref.topology(mesh).items():
        if len(owners) != 1:
            continue
        z = xyz[list(key), 2]
        if np.all(z == 0.5):
            fs["Seam:a" if regions[owners[0]] == 1 else "Seam:b"].append(list(key))
            continue
        fs["exterior"].append(list(key))
        if not np.all(z == 0):
            fs["chamber"].append(list(key))
        if np.all(z == 1):
            fs["top"].append(list(key))
    for side in ("Seam:a", "Seam:b"):
        assert len(fs[side]) == 2 * n**2
    # Node sets also include the midsides of every face.
    for side, b in (("Seam:a", 1), ("Seam:b", 2)):
        ids = np.unique(ref.cells(mesh)[np.array(regions) == b])
        sets[side] = ids[xyz[ids, 2] == 0.5].tolist()
    assert (
        len(fs["chamber"]) == 16 * n * nz + 2 * n * n
        and len(elements) == 12 * n * n * nz
    )
    mesh["face_sets"] = fs
    return mesh, ground, case


def execute(exe, root, key):
    if key in ("graded3", "child3"):
        mesh = cell(**cell_audit.settings(*cell_audit.CASES[key]))
    else:
        layout, h, level = key.split("-")
        mesh = build(layout, int(level), int(h) / 16)
    return run_case(exe, root, key, mesh)


def run_case(exe, root, key, mesh):
    folder = root / (key + "-in")
    folder.mkdir(parents=True)
    files = []
    for item, data in zip(("mesh", "ground", "case"), mesh, strict=True):
        path = folder / (item + ".json")
        path.write_text(
            json.dumps(data, indent=2) + "\n", encoding="utf-8", newline="\n"
        )
        files.append(path)
    job = root / key
    subprocess.run([exe, "prepare-durable-stages-job", *files, "12", job], check=True)
    subprocess.run([exe, "run-stages-job", job], check=True)


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("exe", type=Path)
    p.add_argument("root", type=Path)
    p.add_argument("key")
    a = p.parse_args()
    execute(a.exe, a.root, a.key)
