"""Half-width diagnostic only for a y-symmetric paired Griffiths extrusion."""

from copy import deepcopy

import numpy as np
from griffiths_prism import EDGES, require


def slab(mesh):
    """Scale the single prism layer to the front half of one metre."""
    require(
        len(mesh["regions"]) == 1
        and mesh["regions"][0]["bounds_m"] == [[0, 0, 0], [32, 1, 10]]
        and not (mesh["face_sets"] or mesh["excavation_sets"])
        and set(mesh["node_sets"]) == {"fixed_x", "fixed_z", "all"}
        and mesh["quadrature_order"] == 3,
        "expected a full-width Griffiths layer",
    )
    result = deepcopy(mesh)
    xyz = np.asarray(result["nodes"], float)
    require(np.array_equal(np.unique(xyz[:, 1]), [0, 0.5, 1]), "wrong depth planes")
    xyz[:, 1] *= 0.5
    result["nodes"] = xyz.tolist()
    region = result["regions"][0]
    region["bounds_m"][1][1] = 0.5
    region["volume_m3"] *= 0.5
    return result


def correspondence(half, paired):
    """Prove the two full blocks have independent nodes except on the midplane."""
    small = np.asarray(half["nodes"], float)
    full = np.asarray(paired["nodes"], float)
    index = {tuple(v): i for i, v in enumerate(full)}
    require(len(index) == len(full), "overlapping nodes")
    layers = np.array(
        [
            [index.get((x, 1 - y if upper else y, z), -1) for x, y, z in small]
            for upper in (False, True)
        ]
    )
    a, b = layers
    require(
        np.array_equal(np.unique(layers), np.arange(len(full)))
        and len(np.unique(a)) == len(np.unique(b)) == len(small)
        and np.array_equal(a == b, small[:, 1] == 0.5)
        and np.intersect1d(a, b).size == (a == b).sum(),
        "invalid reflected node map",
    )
    for name, ids in half["node_sets"].items():
        require(
            np.array_equal(
                np.unique(layers[:, ids]), np.sort(paired["node_sets"][name])
            ),
            "different nodal constraints",
        )
    lower = np.asarray(half["tetrahedra10"])
    cells = np.asarray(paired["tetrahedra10"])
    perm = [3, 1, 2, 0]
    edge_id = {tuple(sorted(e)): i + 4 for i, e in enumerate(EDGES)}
    order = perm + [edge_id[tuple(sorted((perm[i], perm[j])))] for i, j in EDGES]
    require(
        np.array_equal(lower[:, :4], half["tetrahedra"])
        and np.array_equal(cells[:, :4], paired["tetrahedra"])
        and np.array_equal(cells, np.concatenate((a[lower], b[lower[:, order]]))),
        "wrong paired element order",
    )
    require(
        half["regions"][0]["volume_m3"] * 2 == paired["regions"][0]["volume_m3"]
        and all(half[k] * 2 == paired[k] for k in ("material_ids", "region_ids")),
        "different layer mass or material",
    )
    return layers
