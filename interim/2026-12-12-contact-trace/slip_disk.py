"""Bound reference slip directly on each subtriangle of a fixed C-02 trajectory."""

import argparse
import math
from pathlib import Path

import numpy as np
from slip_history import (
    CHILDREN,
    FACES,
    HASHES,
    HERE,
    ROOT,
    U,
    accepted,
    check_layout,
    coefficients,
    cone,
    digest,
    geometry,
    groups,
    load,
    sources,
    subdivide,
    write,
)
from slip_reference import upper_component

V = 1 << 35
PART = 1 << 23
HEADER = "side,step,field_lower,signed_lower"
PREFIX = 829


def fraction(a, b, up):
    """Monotone compression duration, including a segment on the closed boundary."""
    if min(a.min(), b.min()) < -(1 << 38) or max(a.max(), b.max()) > 1 << 38:
        raise ValueError("unsafe gap")
    left = np.maximum(a, 0)
    right = np.maximum(b, 0)
    top = (left + right) * PART
    bottom = np.maximum(abs(a - b), 1)
    return np.where(
        (a >= 0) & (b >= 0), PART, (top + (bottom - 1 if up else 0)) // bottom
    )


def travel_step(a, b, width):
    old = a[:, 2]
    new = b[:, 2]
    f0 = fraction(old.min(1), new.min(1), False)[:, None]
    f1 = fraction(old.max(1) + width, new.max(1) + width, True)[:, None]
    if (f0 > f1).any() or (f1 > PART).any():
        raise ValueError("wrong contact duration")
    change = b - a
    lo = change[:, :2].min(2) - width
    hi = change[:, :2].max(2) + width

    def times(x, y):
        lower = lo * np.where(lo < 0, y, x) // PART
        upper = (hi * np.where(hi > 0, y, x) + PART - 1) // PART
        return lower, upper

    # Bound the change of T and T-t separately. The latter vanishes on
    # closed increments; T is constant on fully open increments.
    lower, upper = times(f0, f1)
    l, h = times(PART - f1, PART - f0)
    length = np.minimum(abs(change).max(2) + width, V // 20000 + 1)
    single = (length**2).sum(1) <= (V // 20000) ** 2
    return lower, upper, -h, -l, single[:, None]


def disk(low, high, c0, c1, r0, r1):
    """Project x in [low,high] onto disks of varying center and radius."""
    if np.any(low > high) or np.any(c0 > c1):
        raise ValueError("empty projection box")
    # For fixed transverse distance, projection is nondecreasing in
    # both x_i and c_i (the derivative in x_i lies in [0,1]).
    near = np.maximum(0, np.maximum(low - c1, c0 - high))[:, ::-1]
    far = np.maximum(abs(low - c1), abs(high - c0))[:, ::-1]
    a = c0 - upper_component(c0 - low, near, far, r0, r1)
    b = c1 + upper_component(high - c1, near, far, r0, r1)
    if np.any(a > b):
        raise ValueError("empty slip box")
    return a, b


def update(a, b, width, state):
    t0, t1, off0, off1, s0, s1 = state
    dt0, dt1, da0, da1, single = travel_step(a, b, width)
    x0 = b[:, :2].min(2)
    x1 = b[:, :2].max(2) + width
    p0 = b[:, 2].min(1, keepdims=True)
    p1 = b[:, 2].max(1, keepdims=True) + width
    r0 = 3 * np.maximum(p0, 0) // 2
    r1 = (3 * np.maximum(p1, 0) + 1) // 2
    o0 = off0 + da0
    o1 = off1 + da1
    c0 = np.maximum(t0 + dt0, o0 + x0)
    c1 = np.minimum(t1 + dt1, o1 + x1)
    o0 = np.maximum(o0, c0 - x1)
    o1 = np.minimum(o1, c1 - x0)
    if np.any(o0 > o1):
        raise ValueError("empty travel offset")
    # Every intermediate projection is on the segment from the old slip
    # to its current center. T traverses the segment from t0..t1 to c0..c1.
    low = np.where(single, s0, np.minimum(s0, np.minimum(t0, c0)))
    high = np.where(single, s1, np.maximum(s1, np.maximum(t1, c1)))
    left, right = disk(low, high, c0, c1, r0, r1)
    return c0, c1, o0, o1, left, right


def lower_bounds(left, right):
    n = len(left)
    if (
        not n
        or left.shape != right.shape
        or left.shape[1:] != (2,)
        or np.any(left > right)
    ):
        raise ValueError("invalid slip intervals")
    if left.min() < -(1 << 36) or right.max() > 1 << 36 or n > 2 * 4**8:
        raise ValueError("unsafe slip intervals")
    nearest = np.maximum(0, np.maximum(left, -right))
    m = int(nearest.max())
    if m * m * nearest.size < 1 << 63:
        sq = int((nearest * nearest).sum())
    else:
        sq = sum(int(k) ** 2 for k in nearest.flat)
    # Equal-area cells. The integral of squared slip and the squared
    # norm of the mean have distinct lower bounds and cannot be swapped.
    total = sum(
        max(0, int(lo), -int(hi)) ** 2
        for lo, hi in zip(left.sum(0), right.sum(0), strict=True)
    )
    scale = (U // V) ** 2
    return math.isqrt(sq * scale // n), math.isqrt(total * scale) // n


def probe_index(g, side, depth, anchors):
    triangles = FACES
    for _ in range(depth):
        triangles = ((np.array(CHILDREN) / 2) @ triangles[:, None]).reshape(-1, 3, 2)
    a, b, c = triangles.transpose(1, 0, 2)
    inv = np.linalg.inv(np.stack((b - a, c - a), axis=2))
    index = []
    for i, x in enumerate(g.positions):
        bary = np.einsum("kij,kj->ki", inv, x[:2] - a)
        ids = np.flatnonzero((bary.min(1) >= -1e-13) & (bary.sum(1) <= 1 + 1e-13))
        if not len(ids):
            raise ValueError("outside contact")
        index.extend((i, k) for k in ids)
    pt, cell = np.array(index).T
    with np.load(HERE / "duffy-6" / side / "principal.npz", allow_pickle=False) as file:
        np.testing.assert_array_equal(file["position"], g.positions)
        values = file["slip"]
    if (
        values.shape != (448, 72, 3)
        or not np.isfinite(values).all()
        or values[:, :, 2].any()
    ):
        raise ValueError("wrong probe histories")
    return pt, cell, dict(zip(anchors, values[:, :, :2] * V, strict=True))


def evaluate(six, side, depth, stop):
    g = geometry()
    clock, _, _, ids, other, ix, *_ = sources(g, side)
    check_layout(g, ids, other, ix)
    src = six / side / "record.json"
    record = digest(src)
    if record != load(ROOT / "travel-6-9.json")["sides"][side]["record"]:
        raise ValueError("wrong reference displacement")
    points, cells, check = probe_index(g, side, depth, groups(clock)["anchors"])
    path = accepted(six, side, ix, 6)["u"]
    if len(path) != len(clock) or len(path) != 4156:
        raise ValueError("wrong reference path")
    result = []
    prev = state = None
    zero = np.zeros((2 * 4**depth, 2), dtype=np.int64)
    for i, u in enumerate(path, 1):
        if i % 16 == 1 and stop.exists():
            raise InterruptedError("stop before next slip block")
        v, d, _ = coefficients(u, ids, other, ix)
        if i <= PREFIX and cone(v)[0] != "inside":
            raise ValueError("unexpected initial slip")
        if i >= PREFIX:
            raw = v * V // d
            if any(abs(k) > 1 << 37 for k in raw.flat):
                raise ValueError("unsafe displacement")
            b = subdivide(np.stack((raw, raw), axis=1).astype(np.int64), depth)[:, 0]
            if i == PREFIX:
                state = (
                    b[:, :2].min(2),
                    b[:, :2].max(2) + depth + 1,
                    zero,
                    zero,
                    zero,
                    zero,
                )
            else:
                state = update(prev, b, depth + 1, state)
            prev = b
            left, right = state[-2:]
        else:
            left = right = zero
        if i - 1 in check:
            observed = check.pop(i - 1)[points]
            if (observed < left[cells]).any() or (observed > right[cells]).any():
                raise ValueError(f"probe outside enclosure at {i}")
        result.append(lower_bounds(left, right))
    if check or digest(src) != record:
        raise ValueError("reference changed")
    return result, record


def run(six, work, depth, output, check):
    stop = work / "stop"
    csv = output.with_suffix(".csv")
    if (
        stop.exists()
        or output.suffix != ".json"
        or (not check and (output.exists() or csv.exists()))
    ):
        raise ValueError("invalid output or stop requested")
    lines = [HEADER]
    report = {
        "cells": 2 * 4**depth,
        "units_per_metre": U,
        "projection_units_per_metre": V,
        "sides": {},
    }
    for side in HASHES:
        rows, record = evaluate(six, side, depth, stop)
        for i, (a, b) in enumerate(rows, 1):
            lines.append(f"{side},{i},{a},{b}")
        report["sides"][side] = {
            "record": record,
            "probes": 448 * 72,
            "positive_field": sum(a > 0 for a, b in rows),
            "positive_signed": sum(b > 0 for a, b in rows),
        }
        print(side, report["sides"][side], flush=True)
    body = ("\n".join(lines) + "\n").encode()
    if check:
        if csv.read_bytes() != body:
            raise ValueError("different bounds")
    else:
        with csv.open("xb") as stream:
            stream.write(body)
    report["csv"] = digest(csv)
    write(report, output, check)


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("six", type=Path)
    cli.add_argument("work", type=Path)
    cli.add_argument("output", type=Path)
    cli.add_argument("--depth", type=int, choices=range(2, 7), default=4)
    cli.add_argument("--check", action="store_true")
    run(**vars(cli.parse_args()))
