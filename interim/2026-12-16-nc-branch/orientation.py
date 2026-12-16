"""Independent integer check of the orientation of saved deformed Tet10 fields."""

from fractions import Fraction
from itertools import combinations_with_replacement, permutations

import numpy as np

EDGES = ((0, 1), (1, 2), (0, 2), (0, 3), (1, 3), (2, 3))
TRIPLES = [
    sorted(set(permutations(t))) for t in combinations_with_replacement(range(4), 3)
]


def det(a, b, c):
    return (
        a[0] * (b[1] * c[2] - b[2] * c[1])
        - a[1] * (b[0] * c[2] - b[2] * c[0])
        + a[2] * (b[0] * c[1] - b[1] * c[0])
    )


def sub(a, b):
    return tuple(i - j for i, j in zip(a, b, strict=True))


def coefficients(x, u, cell, *, allow_curved=False):
    # Convert the stored binary64 numbers to integers on a common dyadic scale
    # before adding the displacement. No rounded matrix inverse is needed.
    values = [
        float(t).as_integer_ratio() for field in (x, u) for i in cell for t in field[i]
    ]
    scale = max(q for _, q in values)
    y = [a * (scale // q) for a, q in values]
    ref = [tuple(y[i : i + 3]) for i in range(0, 30, 3)]
    z = [tuple(y[k] + y[k + 30] for k in range(i, i + 3)) for i in range(0, 30, 3)]
    if not allow_curved:
        for k, (a, b) in enumerate(EDGES):
            assert tuple(i + j for i, j in zip(ref[a], ref[b], strict=True)) == tuple(
                2 * i for i in ref[k + 4]
            )
    # Even on a straight grid, rounding a sixth can perturb the midside
    # coordinates. Enclose the actual denominator polynomial as well.
    base = determinants(ref)
    if min(base) <= 0:
        raise ValueError("orientation of undeformed cell")
    # The determinant ratio is a convex combination of coefficient
    # ratios with weights proportional to the positive base controls.
    return [Fraction(a, b) for a, b in zip(determinants(z), base, strict=True)]


def determinants(z):
    gradients = []
    for i in range(4):
        # Edge derivative at i towards j of a quadratic through {0, 1/2, 1}.
        dirs = [(0, 0, 0)] * 4
        for j in range(4):
            if i != j:
                mid = z[4 + EDGES.index(tuple(sorted((i, j))))]
                dirs[j] = tuple(4 * mid[a] - 3 * z[i][a] - z[j][a] for a in range(3))
        gradients.append([sub(dirs[j], dirs[0]) for j in (1, 2, 3)])
    # Symmetric polarization of the trilinear determinant. These are the
    # Bernstein coefficients multiplied by group size in both maps.
    return [
        sum(det(gradients[a][0], gradients[b][1], gradients[c][2]) for a, b, c in group)
        for group in TRIPLES
    ]


def certify(mesh, active, u, *, allow_curved=False):
    low = None
    corner = None
    for e in np.flatnonzero(active):
        cell = mesh["tetrahedra10"][e]
        controls = coefficients(mesh["nodes"], u, cell, allow_curved=allow_curved)
        q = min(controls)
        if low is None or q < low:
            low = q
        for local, k in enumerate((0, 10, 16, 19)):
            entry = (controls[k], int(e), local, cell[local])
            if corner is None or entry < corner:
                corner = entry
    value, e, k, node = corner
    if low > 0:
        classification = "positive"
    elif value < 0:
        classification = "negative_at_vertex"
    else:
        classification = "unresolved"
    return {
        "lower": float(low),
        "vertex_min": float(value),
        "vertex_ratio": str(value),
        "element": e,
        "vertex": k,
        "node": node,
        "position": mesh["nodes"][node],
        "orientation": classification,
    }
