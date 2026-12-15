"""Signed volume integrals for the trial's affine TET4 and straight TET10 meshes."""

import base64
import json
from fractions import Fraction
from itertools import combinations, product
from math import ceil, floor, lcm
from pathlib import Path

if __package__:
    from . import trial_release
    from .trial_strain import LABEL, ORDER, cross, element, vector
else:
    import trial_release
    from trial_strain import LABEL, ORDER, cross, element, vector

ML = 10**6
BOUND = 10**9


def transform(nodes, tet, ids):
    """Build the directional derivative along each edge at its start."""
    volume, basis = element(nodes, tet)
    mids = {}
    if ids != tet:
        element(nodes, tet, ids)
        lookup = {nodes[n]: n for n in ids[4:]}
        for i, j in combinations(tet, 2):
            middle = tuple((nodes[i][a] + nodes[j][a]) / 2 for a in range(3))
            mids[i, j] = mids[j, i] = lookup[middle]

    def rows(displacements):
        for i in tet:
            vectors = {}
            for j in tet:
                if i == j:
                    continue
                if mids:
                    vectors[j] = [
                        4 * displacements[mids[i, j]][a]
                        - 3 * displacements[i][a]
                        - displacements[j][a]
                        for a in range(3)
                    ]
                else:
                    vectors[j] = [
                        displacements[j][a] - displacements[i][a] for a in range(3)
                    ]
            yield tuple(
                tuple(
                    int(a == b) + sum(v[a] * basis[n][b] for n, v in vectors.items())
                    for b in range(3)
                )
                for a in range(3)
            )

    return volume, rows


def coefficients(matrices):
    """Group the 64 mixed row determinants into 20 degree-three Bernstein coefficients."""
    if len(matrices) != 4:
        raise ValueError("expected gradients at four vertices")
    unit = lcm(*(v.denominator for m in matrices for row in m for v in row))
    scaled = [
        [[v.numerator * (unit // v.denominator) for v in row] for row in m]
        for m in matrices
    ]
    groups = {}
    for i, j, k in product(range(4), repeat=3):
        first = scaled[i][0]
        other = cross(scaled[j][1], scaled[k][2])
        det = sum(first[a] * other[a] for a in range(3))
        groups.setdefault(tuple(sorted((i, j, k))), []).append(det)
    return {
        key: Fraction(sum(values), len(values) * unit**3)
        for key, values in groups.items()
    }


def measure(rule, field):
    volume, rows = rule
    matrices = list(rows(field))
    coeff = coefficients(matrices).values()
    low, high = min(coeff), max(coeff)
    if floor(low * BOUND) <= 0:
        raise ValueError("positive local volume ratio not certified")
    deformed = volume * sum(coeff) / 20
    trace = sum(m[i][i] for m in matrices for i in range(3)) / 4 - 3
    return volume, deformed, volume * trace, low, high


def merge(cells):
    return (
        *[sum(c[k] for c in cells) for k in range(3)],
        min(c[3] for c in cells),
        max(c[4] for c in cells),
    )


def state(cell):
    initial, final, linear, lo, hi = cell
    return [
        float(final),
        float((final - initial) * ML),
        float(linear * ML),
        floor(lo * BOUND),
        ceil(hi * BOUND),
    ]


def delta(left, right):
    change = right[1] - left[1]
    linear = right[2] - left[2]
    return [float(x * ML) for x in (change, linear, change - linear, change / left[0])]


def case(sample):
    mesh = json.loads(base64.b64decode(sample["downloads"]["mesh.json"], validate=True))
    nodes = [vector(x) for x in mesh["nodes"]]
    tets = mesh["tetrahedra"]
    ids = mesh.get("tetrahedra10", tets)
    if (
        mesh["units"] != "m-kN-kPa"
        or mesh["axis"] != "z_up"
        or len(tets) != 12
        or mesh["region_ids"] != [1] * 6 + [2] * 6
        or len(nodes) != (12 if sample["id"] in ORDER[:2] else 54)
        or any(len(row) != (4 if sample["id"] in ORDER[:2] else 10) for row in ids)
    ):
        raise ValueError("unexpected mesh for volume integration")
    rules = [transform(nodes, t, row) for t, row in zip(tets, ids, strict=True)]
    if any(
        v != Fraction(1, 12)
        or any(not i // 6 <= nodes[n][2] * 2 <= i // 6 + 1 for n in tets[i])
        for i, (v, _) in enumerate(rules)
    ):
        raise ValueError("unexpected reference layers")
    history = []
    for i, (frame, u) in enumerate(
        zip(sample["frames"], sample["displacements_m"], strict=True)
    ):
        if (
            frame["frame_index"] != i
            or frame["name"] not in LABEL
            or frame["active_elements"] != 12
            or frame["active_nodes"] != len(nodes)
            or len(u) != len(nodes)
        ):
            raise ValueError("invalid volume stage")
        field = [vector(x) for x in u]
        cells = [measure(rule, field) for rule in rules]
        history.append([*cells, merge(cells[:6]), merge(cells[6:]), merge(cells)])
    return {
        "id": sample["id"],
        "title": sample["title"],
        "stages": [f["name"] for f in sample["frames"]],
        "initial": [float(c[0]) for c in history[0]],
        "states": [[state(c) for c in cells] for cells in history],
        "changes": [
            [[delta(x, y) for x, y in zip(a, b, strict=True)] for b in history]
            for a in history
        ],
    }


def render(samples, *, version=trial_release.CURRENT):
    if [s["id"] for s in samples] != list(ORDER) or [
        len(s["frames"]) for s in samples
    ] != [3, 3, 7, 7, 9]:
        raise ValueError("expected 29 stages")
    data = [[case(s) for s in samples], LABEL]
    template = Path(__file__).with_suffix(".html").read_text(encoding="utf8")
    template = template.replace("試用版 __VERSION__", trial_release.label(version))
    if template.count("__VOLUME__") != 1:
        raise ValueError("wrong volume template")
    payload = json.dumps(
        data, ensure_ascii=False, allow_nan=False, separators=(",", ":")
    )
    return template.replace("__VOLUME__", payload.replace("<", r"\u003c")).encode()
