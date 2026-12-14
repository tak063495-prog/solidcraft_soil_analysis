"""Tighten the nominal maximum with exact common-planar-coordinate subdivision."""

import heapq
import math
from itertools import combinations_with_replacement, count, product

import numpy as np
from audit_managed import require
from fine_compare import subdivide
from fine_envelope import EDGES, corrected, integers, squares

# All branch priorities use the same integer denominator, including root leaves.
DEPTH = 15
WEIGHTS = ((1, 0, 0), (0, 1, 0), (0, 0, 1))
PARTS = ((0, 1, 2), (1, 3, 4), (2, 4, 5), (1, 4, 2))
PAIRS = tuple(combinations_with_replacement(range(3), 2))


def depth_pieces(child, interval, split):
    """Keep the entire depth domain, using the same denominator in both cases."""
    lo, hi = interval
    if split:
        return [
            (child[:, :3], (2 * lo, lo + hi)),
            (child[:, 2:], (lo + hi, 2 * hi)),
        ]
    # The middle coefficient of the left half is (P0+P1)/2.
    # Recover P1 exactly at the current scale rather than sampling the curve.
    a, ab, c = child[:, 0], child[:, 1], child[:, 4]
    return [(np.stack((a, 2 * ab - a, c), axis=1), (2 * lo, 2 * hi))]


def certify(control, low, high, scale, budget=4096, *, selective=False):
    """Bound the peak without treating the two thickness parameters as equal."""
    # A level-zero control has denominator 4*scale. Each split adds a factor 16.
    factor = 16**DEPTH
    floor = 16 * int(max(low)) * factor**2
    prior = int(max(high)) * (factor // 16) ** 2
    require(prior >= floor, "lost a node")
    divisor = 4 * scale * factor
    heap, serial = [], count()
    witness = None

    def add(net, level, key, tri, offsets):
        nonlocal floor, witness
        square = squares(net[0, :, :, None, :] - net[1, :, None, :, :])
        mul = 256 ** (DEPTH - level)
        upper = int(square.max()) * mul
        if upper <= floor:
            return
        # A vertex in the triangle and endpoints of both thickness intervals
        # evaluate the polynomial itself, not merely a control coefficient.
        corners = square[[0, 3, 5], ::2, ::2]
        observed = int(corners.max()) * mul
        if observed > floor:
            a, b, c = map(int, np.unravel_index(corners.argmax(), corners.shape))
            floor = observed
            witness = {
                "prism": key[0] + 1,
                "cells": list(key[1:]),
                "denominator": 2**level,
                "weights": list(tri[a]),
                "parameters": [offsets[0][b], offsets[1][c]],
            }
        if upper > floor:
            heapq.heappush(heap, (-upper, next(serial), net, level, key, tri, offsets))

    for p in np.flatnonzero(high > 256 * 16 * max(low)):
        for a, b in combinations_with_replacement(range(6), 2):
            add(control[p, [a, b]], 0, (int(p), a, b), WEIGHTS, ((0, 1), (0, 1)))

    steps = 0
    while heap and steps < budget:
        limit = min(prior, -heap[0][0])
        if limit <= floor or corrected(limit, scale * factor) == corrected(
            floor, scale * factor
        ):
            break
        _, _, net, level, key, tri, offsets = heap[0]
        if level == DEPTH:
            break
        heapq.heappop(heap)
        mid = [
            tuple(x + y for x, y in zip(tri[i], tri[j], strict=True)) for i, j in PAIRS
        ]
        split = (True, True)
        if selective:
            # End controls are already attained in the corresponding depth
            # coordinate. Only bisect a depth with a middle control at the peak.
            diff = squares(net[0, :, :, None, :] - net[1, :, None, :, :])
            _, s, t = np.unravel_index(diff.argmax(), diff.shape)
            split = (s == 1, t == 1)
        for part, child in zip(PARTS, subdivide(net), strict=True):
            subtriangle = tuple(mid[i] for i in part)
            for (a, ia), (b, ib) in product(
                depth_pieces(child[0], offsets[0], split[0]),
                depth_pieces(child[1], offsets[1], split[1]),
            ):
                add(
                    np.stack((a, b)),
                    level + 1,
                    key,
                    subtriangle,
                    (ia, ib),
                )
        steps += 1
    require(floor <= prior, "sample exceeds earlier upper bound")
    upper = min(prior, max(floor, -heap[0][0] if heap else 0))
    return {
        "nominal_floor_pm": math.isqrt(floor * 10**24) // divisor,
        "nominal_ceil_pm": corrected(upper, scale * factor) - 2,
        "rounded_mesh_ceil_pm": corrected(upper, scale * factor),
        "bisections": steps,
        "witness": witness,
    }


def check_witness(report, field, layers, cells, links, xyz):
    """Re-evaluate the reported pair independently in the Tet10 Lagrange basis."""
    witness = report["witness"]
    if witness is None:
        return
    values, scale = integers(field)
    nominal = np.rint(80 * np.asarray(xyz)).astype(np.int64)
    size = witness["denominator"]
    weights = witness["weights"]
    require(sum(weights) == size and min(weights) >= 0, "invalid witness triangle")
    points, vectors = [], []
    q = size**2
    for cell, t in zip(witness["cells"], witness["parameters"], strict=True):
        require(0 <= t <= size and 0 <= cell < 6, "invalid depth interval")
        j = (witness["prism"] - 1) * 3 + cell % 3
        ids = layers[cell // 3, cells[j]]
        b = [0] * 4
        for w, (p, r) in zip(weights, links[j], strict=True):
            b[p] += w * (size - t)
            b[r] += w * t
        require(sum(b) == q, "invalid tetrahedral point")
        nodes = [w * (2 * w - q) for w in b] + [4 * b[p] * b[r] for p, r in EDGES]
        vectors.append(sum(n * v for n, v in zip(nodes, values[ids], strict=True)))
        points.append(np.asarray(b, dtype=object) @ nominal[ids[:4]])
    require(np.array_equal(points[0][[0, 2]], points[1][[0, 2]]), "different x,z")
    norm = int(squares(vectors[0] - vectors[1]))
    require(
        math.isqrt(norm * 10**24) // (scale * q * q) == report["nominal_floor_pm"],
        "different witness value",
    )
    witness["points_m"] = [[float(x / (80 * q)) for x in row] for row in points]
