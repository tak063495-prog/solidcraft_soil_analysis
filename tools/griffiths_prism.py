"""Conforming single-layer Tet10 splits of the pinned Griffiths slope."""

import numpy as np
from plastic_spatial_convergence import EDGES


def require(test, message):
    if not test:
        raise ValueError(message)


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
