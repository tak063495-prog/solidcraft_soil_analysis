"""Dry, pressure-controlled NC-01 companion. Upper block supported by contact only."""

import argparse
import json
from pathlib import Path

from fem_reference import EDGES
from nc_excavation_cases import inputs
from refine_surface_support import refine_with_supports

PRESSURE = 100.0


def cell(
    level=1, *, order=3, divisions=128, sparse=False, refine_path=1, base_height=0.25
):
    if refine_path not in (1, 2, 4, 8):
        raise ValueError("unsupported loading path refinement")
    if level not in (0, 1, 2) or divisions not in (4, 8, 16, 32, 64, 128, 256):
        raise ValueError("unsupported mesh or excavation increment")
    mesh, ground, case = inputs("coarse" if level == 0 else "bottom", order=order)
    if base_height != 0.25:
        if level == 0 or base_height not in (0.125, 0.1875):
            raise ValueError("unsupported lower layer height")
        # An interior diagonal can span z=0 to z=0.5. Move only the corner
        # plane, then reconstruct *every* midpoint on its actual edge.
        points = mesh["nodes"]
        for i in {j for t in mesh["tetrahedra10"] for j in t[:4]}:
            if points[i][2] == 0.25:
                points[i][2] = base_height
        for t in mesh["tetrahedra10"]:
            for mid, (i, j) in zip(t[4:], EDGES, strict=True):
                points[mid][2] = (points[t[i]][2] + points[t[j]][2]) / 2
    if level == 2:
        mesh, _ = refine_with_supports(mesh, ["bottom"])
    xyz = mesh["nodes"]
    # Never load the bonded underside or either side of the intact contact.
    bottom = set(mesh["node_sets"]["bottom"])
    if bottom != {i for i, x in enumerate(xyz) if x[2] == 0}:
        raise ValueError("support does not cover the base")
    faces = [face for face in mesh["face_sets"]["exterior"] if not set(face) <= bottom]
    if len(faces) != 18 * 4**level or len(bottom) != (2 ** (level + 1) + 1) ** 2:
        raise ValueError("unexpected pressure or support trace")
    mesh["face_sets"]["chamber"] = faces
    loads = ground["initialization"]["geostatic"]["base_loads"]["surface_loads"]
    if loads[0] != {
        "kind": "pressure",
        "face_set": "exterior",
        "pressure_kpa": PRESSURE,
    }:
        raise ValueError("expected isotropic total seed pressure")
    loads[0]["face_set"] = "chamber"
    # Keep aggregate reaction and moment imbalance below 1e-6 kN and
    # 1e-6 kN m for this 1 m cell, including coarsest mesh and fine steps.
    case["settings"]["relative_force_tolerance"] = 1e-10
    ground["initialization"]["relative_equilibrium_tolerance"] = 1e-10
    case["joint_system"]["joints"][0]["exposed_pressure_kpa"] = PRESSURE
    case["stages"][-1]["initial_increment"] = 1 / divisions
    case["settings"]["initial_increment"] /= refine_path
    for stage in case["stages"][:2]:
        stage["initial_increment"] /= refine_path
    if sparse or level == 2:
        settings = case["settings"]
        settings.pop("dense_residual_method")
        settings.pop("mcc_split_direction")
        settings.update(
            maximum_free_dofs=5000,
            linear_solver={
                "method": "sparse_gmres_ilu0",
                "options": {
                    "restart": 160,
                    "maximum_iterations": 3000,
                    "pivot_tolerance": 1e-14,
                },
            },
        )
    return mesh, ground, case


def write(out, **kwargs):
    files = cell(**kwargs)
    out.mkdir(parents=True)
    for key, data in zip(("mesh", "ground", "case"), files, strict=True):
        (out / (key + ".json")).write_text(
            json.dumps(data, indent=2, allow_nan=False) + "\n",
            encoding="utf-8",
            newline="\n",
        )


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("output", type=Path)
    p.add_argument("--level", type=int, choices=(0, 1, 2), default=1)
    p.add_argument("--order", type=int, choices=(3, 4, 5), default=3)
    p.add_argument("--divisions", type=int, default=128)
    p.add_argument("--sparse", action="store_true")
    p.add_argument("--refine-path", type=int, default=1)
    p.add_argument("--base-height", type=float, default=0.25)
    args = p.parse_args()
    write(
        args.output,
        level=args.level,
        order=args.order,
        divisions=args.divisions,
        sparse=args.sparse,
        refine_path=args.refine_path,
        base_height=args.base_height,
    )
