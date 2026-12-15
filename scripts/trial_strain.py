"""Kinematic element averages on the undeformed straight-sided trial meshes.

Keep all derivatives and frame differences rational through conversion to
microstrain. A quadratic displacement on an affine tetrahedron has a linear
gradient, so its centroid gradient equals its element average.
"""

import base64
import json
import math
from fractions import Fraction
from itertools import combinations
from pathlib import Path

if __package__:
    from . import trial_release
    from .trial_sheet import LABEL, ORDER
else:
    import trial_release
    from trial_sheet import LABEL, ORDER

FIELDS = ("xx", "yy", "zz", "xy", "yz", "xz", "volume")


def vector(values):
    if len(values) != 3 or any(
        type(x) not in (int, float) or not math.isfinite(x) for x in values
    ):
        raise ValueError("invalid coordinate or displacement")
    return tuple(Fraction(x) for x in values)


def cross(a, b):
    return tuple(a[i] * b[j] - a[j] * b[i] for i, j in ((1, 2), (2, 0), (0, 1)))


def element(nodes, vertices, quadratic=None):
    ids = vertices if quadratic is None else quadratic
    size = 4 if quadratic is None else 10
    if (
        len(vertices) != 4
        or len(ids) != size
        or ids[:4] != vertices
        or any(type(i) is not int or not 0 <= i < len(nodes) for i in ids)
        or len(set(ids)) != size
    ):
        raise ValueError("invalid tetrahedron connectivity")
    p, q, r, s = (nodes[i] for i in vertices)
    a, b, c = ([t[k] - p[k] for k in range(3)] for t in (q, r, s))
    normals = cross(b, c), cross(c, a), cross(a, b)
    determinant = sum(a[i] * normals[0][i] for i in range(3))
    if not determinant:
        raise ValueError("degenerate tetrahedron")
    gradients = [tuple(Fraction(x, determinant) for x in normal) for normal in normals]
    gradients.insert(0, tuple(-sum(column) for column in zip(*gradients, strict=True)))
    if quadratic is None:
        weights = dict(zip(ids, gradients, strict=True))
    else:
        # At all four barycentric coordinates 1/4, the four vertex
        # basis derivatives vanish and the edge derivative is grad_i+grad_j.
        weights = {}
        for i, j in combinations(range(4), 2):
            midpoint = tuple(
                (nodes[vertices[i]][k] + nodes[vertices[j]][k]) / 2 for k in range(3)
            )
            matches = [m for m in ids[4:] if nodes[m] == midpoint]
            if len(matches) != 1 or matches[0] in weights:
                raise ValueError("expected six distinct edge midpoints")
            weights[matches[0]] = tuple(
                gradients[i][k] + gradients[j][k] for k in range(3)
            )
    return abs(determinant) / 6, weights


def strain(weights, displacements):
    gradient = [
        [sum(displacements[n][i] * w[j] for n, w in weights.items()) for j in range(3)]
        for i in range(3)
    ]
    normal = [gradient[i][i] for i in range(3)]
    shear = [gradient[i][j] + gradient[j][i] for i, j in ((0, 1), (1, 2), (0, 2))]
    return (*normal, *shear, sum(normal))


def case(sample):
    mesh = json.loads(base64.b64decode(sample["downloads"]["mesh.json"], validate=True))
    nodes = [vector(x) for x in mesh["nodes"]]
    tets = mesh["tetrahedra"]
    order = 2 if sample["id"] in ORDER[2:] else 1
    if (
        mesh["units"] != "m-kN-kPa"
        or mesh["axis"] != "z_up"
        or len(tets) != 12
        or len(nodes) != (54 if order == 2 else 12)
        or ("tetrahedra10" in mesh) != (order == 2)
        or mesh["region_ids"] != [1] * 6 + [2] * 6
    ):
        raise ValueError("unexpected trial mesh")
    cells = []
    rules = []
    for i, (tet, quad) in enumerate(
        zip(tets, mesh.get("tetrahedra10", [None] * len(tets)), strict=True)
    ):
        if (quad is None) != (order == 1):
            raise ValueError("inconsistent element order")
        volume, weights = element(nodes, tet, quad)
        layer = i // 6
        if volume != Fraction(1, 12) or any(
            not layer <= nodes[n][2] * 2 <= layer + 1 for n in tet
        ):
            raise ValueError("unexpected layer geometry")
        rules.append(weights)
        cells.append(
            {"vertices": tet, "nodes": quad or tet, "layer": layer, "m3": float(volume)}
        )
    stages = []
    history = []
    for i, (f, u) in enumerate(
        zip(sample["frames"], sample["displacements_m"], strict=True)
    ):
        if (
            f["active_elements"] != len(tets)
            or f["active_nodes"] != len(nodes)
            or len(u) != len(nodes)
            or f["frame_index"] != i
            or f["name"] not in LABEL
        ):
            raise ValueError("invalid strain stage")
        stages.append(f["name"])
        field = [vector(v) for v in u]
        values = [strain(rule, field) for rule in rules]
        # All six elements in each layer have the same volume.
        for start in (0, 6):
            values.append(
                tuple(
                    sum(column) / 6
                    for column in zip(*values[start : start + 6], strict=True)
                )
            )
        history.append(values)

    def micro(a, b):
        return [
            [float((x - y) * 10**6) for x, y in zip(row, base, strict=True)]
            for row, base in zip(a, b, strict=True)
        ]

    zero = [(0,) * len(FIELDS)] * (len(rules) + 2)
    return {
        "id": sample["id"],
        "title": sample["title"],
        "order": order,
        "points": mesh["nodes"],
        "cells": cells,
        "stages": stages,
        "total": [micro(a, zero) for a in history],
        "diff": [[micro(a, b) for a in history] for b in history],
    }


def render(samples, *, version=trial_release.CURRENT):
    if [s["id"] for s in samples] != list(ORDER) or [
        len(s["frames"]) for s in samples
    ] != [3, 3, 7, 7, 9]:
        raise ValueError("expected all 29 trial stages")
    data = [[case(s) for s in samples], LABEL, FIELDS]
    template = Path(__file__).with_suffix(".html").read_text(encoding="utf8")
    template = template.replace("試用版 __VERSION__", trial_release.label(version))
    if template.count("__STRAIN__") != 1:
        raise ValueError("invalid strain template")
    payload = json.dumps(
        data, ensure_ascii=False, allow_nan=False, separators=(",", ":")
    )
    return template.replace("__STRAIN__", payload.replace("<", r"\u003c")).encode()
