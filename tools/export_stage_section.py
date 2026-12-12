"""Export straight Tet4/Tet10 sections from complete displacement-based stage results."""

import argparse
import hashlib
import json
from pathlib import Path
import re

import numpy as np
from export_joint_review import checked_mesh
from export_solidcraft_view import EDGES, scene_frame

TEMPLATE = Path(__file__).with_name("stage_section.html")


def require(condition, reason):
    if not condition:
        raise ValueError(reason)


def geometry(mesh):
    require(
        mesh["axis"] == "z_up" and mesh["units"] == "m-kN-kPa",
        "expected z-up, m-kN-kPa",
    )
    xyz = np.asarray(mesh["nodes"], dtype=float)
    cells = np.asarray(mesh.get("tetrahedra10") or mesh["tetrahedra"])
    require(
        xyz.ndim == 2 and xyz.shape[1] == 3 and np.isfinite(xyz).all(), "invalid nodes"
    )
    require(
        cells.ndim == 2
        and cells.shape[1] in (4, 10)
        and len(cells)
        and cells.dtype.kind in "iu"
        and cells.min() >= 0
        and cells.max() < len(xyz),
        "invalid tetrahedra",
    )
    corners = xyz[cells[:, :4]]
    basis = corners[:, 1:] - corners[:, :1]
    size = np.linalg.norm(basis, axis=2).max(axis=1)
    require(
        np.all(size > 0) and np.all(np.abs(np.linalg.det(basis)) > 1e-13 * size**3),
        "degenerate tetrahedron",
    )
    # A quadratic displacement field on a straight-sided Tet10 can be
    # evaluated with the affine corner map. Reject a curved reference cell.
    if cells.shape[1] == 10:
        for j, (a, b) in enumerate(EDGES):
            delta = (xyz[cells[:, 4 + j]] - corners[:, a]) - (
                corners[:, b] - corners[:, a]
            ) * 0.5
            require(
                np.all(np.linalg.norm(delta, axis=1) <= 1e-10 * size),
                "curved Tet10 geometry is not supported",
            )
    return xyz, cells


def compact(view, cells, count):
    ids = np.asarray(view["active_element_ids"])
    nodes = np.asarray(view["active_node_ids"])
    fields = view["cell_fields"]
    s = np.asarray(fields["effective_stress_compression_positive_kpa"], float)
    require(
        s.shape == (len(ids), 6) and np.isfinite(s).all(), "invalid effective stress"
    )
    # Cell values are volume-weighted averages, without extrapolation to nodes.
    static = [None] * len(cells)
    for row, i in enumerate(ids):
        static[i] = [
            int(fields["material_id"][row]),
            int(fields["region_id"][row]),
            float(np.mean(s[row, :3])),
            float(s[row, 2]),
            float(fields["void_ratio"][row]),
        ]
    require(np.array_equal(nodes, np.unique(cells[ids])), "wrong active node set")
    data = {}
    for out, key in (
        ("u", "displacement_m"),
        ("total", "total_displacement_from_seed_m"),
        ("increment", "stage_displacement_increment_m"),
    ):
        arr = np.asarray(view["node_fields"][key], float)
        require(
            arr.shape == (len(nodes), 3) and np.isfinite(arr).all(),
            "invalid displacement",
        )
        buf = [None] * count
        for i, v in zip(nodes, arr, strict=True):
            buf[i] = (v * 1000).tolist()
        data[out] = buf
    return dict(
        name=view["name"],
        cells=static,
        active=len(ids),
        residual=view["relative_force_residual"],
        **data,
    )


def build(mesh, result, digest):
    require(
        re.fullmatch(r"soil-fem-stage-result/(?:[1-9]|1[0-5])", result["schema"]),
        "expected standard displacement stage result",
    )
    require(
        result["complete"] is True and result.get("failure_reason") is None,
        "incomplete analysis",
    )
    source = result["provenance"]
    require(
        re.fullmatch("[0-9a-f]{64}", source["mesh_sha256"]), "invalid mesh identity"
    )
    frames = result["frames"]
    stages = result["case"]["stages"]
    require(
        len(frames) == 1 + len(stages)
        and frames[-1]["state"] == result["last_committed"],
        "missing frames or mismatched final state",
    )
    xyz, cells = geometry(mesh)
    data = []
    for i, f in enumerate(frames):
        require(
            f["state"]["stage_index"] == i
            and isinstance(f["name"], str)
            and (
                not i
                or (
                    stages[i - 1]["name"] == f["name"]
                    and f["state"]["stage_progress"] == 1
                )
            ),
            "inconsistent stage identity",
        )
        view, _ = scene_frame(mesh, result, i)
        data.append(compact(view, cells, len(xyz)))
    return dict(
        schema="soil-fem-stage-section/1",
        mesh=source["mesh_sha256"],
        source=digest,
        solver=source["solver_binary_sha256"],
        xyz=xyz.tolist(),
        cells=cells.tolist(),
        frames=data,
    )


def render(data):
    template = TEMPLATE.read_text(encoding="utf-8")
    require(template.count("__SECTION__") == 1, "invalid template")
    payload = json.dumps(
        data, ensure_ascii=False, allow_nan=False, separators=(",", ":")
    )
    return template.replace("__SECTION__", payload.replace("<", "\\u003c"))


def export(mesh, result, output, solver):
    raw = result.read_bytes()
    run = json.loads(raw)
    digest = hashlib.sha256(raw).hexdigest()
    del raw
    nodes = checked_mesh(mesh, solver, run["provenance"]["mesh_sha256"])
    data = build(nodes, run, digest)
    page = render(data)
    with output.open("x", encoding="utf-8", newline="\n") as f:
        f.write(page)
    print(
        f"Exported {len(data['frames'])} frames, {len(data['cells'])} cells to {output}"
    )


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("mesh", type=Path)
    cli.add_argument("result", type=Path)
    cli.add_argument("output", type=Path)
    cli.add_argument(
        "--solver", type=Path, required=True, help="solver for typed mesh identity"
    )
    a = cli.parse_args()
    export(a.mesh, a.result, a.output, a.solver)
