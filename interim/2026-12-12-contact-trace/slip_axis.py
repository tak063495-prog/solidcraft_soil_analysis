"""Enclose the d6 reference slip on the closed C-02 reversal in a rotated basis."""

import argparse
import hashlib
from pathlib import Path

import numpy as np
from slip_disk import (
    HASHES,
    ROOT,
    U,
    V,
    accepted,
    check_layout,
    coefficients,
    digest,
    geometry,
    groups,
    load,
    lower_bounds,
    probe_index,
    sources,
    subdivide,
    travel_step,
    update,
    write,
)
from slip_history import strict_open
from slip_reference import project

# A rational orthogonal frame close to the (5,3) shear direction.
X, Y, D = 1020, 611, 1189
START, OPEN, RETURN, FIRST, LAST = 1039, 1050, 2002, 2013, 3542
HEADER = "side,step,field_lower,signed_lower"


def rotate(c, den):
    """Apply one exact rotation to the P4 coefficients before rounding."""
    if X * X + Y * Y != D * D or c.dtype != object or den <= 0:
        raise ValueError("wrong rotation input")
    a, b, p = c.transpose(1, 0, 2)
    q = np.stack((X * a + Y * b, X * b - Y * a, D * p), axis=1)
    raw = q * V // (den * D)
    if any(abs(v) > 1 << 30 for v in raw.flat):
        raise ValueError("unsafe displacement")
    return raw.astype(np.int64)


def elastic(a, b, width, lo, hi):
    """On a fully closed, single-substep segment, E' = proj(E+delta t)."""
    change = b - a
    length = np.minimum(abs(change).max(2) + width, V // 20000 + 1)
    if (length**2).sum(1).max() > (V // 20000) ** 2:
        raise ValueError("multiple substeps possible")
    if min(a[:, 2].min(), b[:, 2].min()) < 0:
        raise ValueError("open contact")
    r0 = 3 * b[:, 2].min(1, keepdims=True) // 2
    r1 = (3 * (b[:, 2].max(1, keepdims=True) + width) + 1) // 2
    delta = change[:, :2]
    return project(lo + delta.min(2) - width, hi + delta.max(2) + width, r0, r1)


def departure(a, b, width, lower, upper):
    # Slip on the whole-open frame is T; its earlier value is immaterial.
    dt0, dt1, *_ = travel_step(a, b, width)
    return lower + dt0, upper + dt1


def reset(x, lo, hi, width):
    if x[:, 2].max() + width >= 0:
        raise ValueError("not strictly open")
    return lo, hi, lo - x[:, :2].max(2) - width, hi - x[:, :2].min(2), lo, hi


def evaluate(six, side, depth, stop):
    g = geometry()
    clock, _, _, ids, other, ix, *_ = sources(g, side)
    check_layout(g, ids, other, ix)
    src = six / side / "record.json"
    record = digest(src)
    if record != load(ROOT / "travel-6-9.json")["sides"][side]["record"]:
        raise ValueError("wrong reference")
    path = accepted(six, side, ix, 6)["u"]
    if len(path) != len(clock) or len(path) != 4156:
        raise ValueError("wrong clock")
    anchors = groups(clock)["anchors"]
    points, cells, check = probe_index(g, side, depth, anchors)
    window = {i for i in anchors if FIRST <= i + 1 <= LAST}
    tested = set()
    rows = []
    old = None
    width = depth + 1
    for i, v in enumerate(path[:LAST], 1):
        if i % 8 == 1 and stop.exists():
            raise InterruptedError("requested stop")
        c, d, k = coefficients(v, ids, other, ix)
        if i <= START and k not in ("compression", "zero"):
            raise ValueError("early opening")
        if OPEN <= i <= RETURN and not (k == "open" and strict_open(c[:, 2])):
            raise ValueError("unexpected reclosure")
        if i < START or OPEN < i < RETURN:
            continue
        raw = rotate(c, d)
        x = subdivide(np.stack((raw, raw), axis=1), depth)[:, 0]
        if i == START:
            left, right = x[:, :2].min(2), x[:, :2].max(2) + width
        elif i <= OPEN:
            left, right = departure(old, x, width, left, right)
        elif i == RETURN:
            state = reset(x, left, right, width)
        elif i <= FIRST:
            state = update(old, x, width, state)
            if i == FIRST:
                t0, t1, o0, o1, left, right = state
                lo, hi = t0 - right, t1 - left
        else:
            lo, hi = elastic(old, x, width, lo, hi)
            t0 = o0 + x[:, :2].min(2)
            t1 = o1 + x[:, :2].max(2) + width
            left, right = t0 - hi, t1 - lo
        old = x
        if i >= FIRST:
            if i - 1 in window:
                v = check[i - 1][points]
                rotated = v @ np.array([[X, -Y], [Y, X]]) / D
                if (rotated < left[cells]).any() or (rotated > right[cells]).any():
                    raise ValueError(f"observation outside enclosure at {i}")
                tested.add(i - 1)
            rows.append((i, *lower_bounds(left, right)))
    if (
        len(rows) != LAST - FIRST + 1
        or not tested
        or tested != window
        or digest(src) != record
    ):
        raise ValueError("wrong coverage or changed source")
    return rows, {"record": record, "probes": len(tested) * 72}


def run(six, work, output, depth, check):
    stop = work / "stop"
    csv = output.with_suffix(".csv")
    if (
        stop.exists()
        or output.suffix != ".json"
        or (not check and (output.exists() or csv.exists()))
    ):
        raise ValueError("invalid output or stop requested")
    report = {
        "cells": 2 * 4**depth,
        "axes": [X, Y, D],
        "units_per_metre": U,
        "projection_units_per_metre": V,
        "sides": {},
    }
    lines = [HEADER]
    for side in HASHES:
        rows, report["sides"][side] = evaluate(six, side, depth, stop)
        print(
            side,
            len(rows),
            report["sides"][side],
            min(r[1] for r in rows),
            min(r[2] for r in rows),
            flush=True,
        )
        for row in rows:
            lines.append(",".join(map(str, (side, *row))))
    raw = ("\n".join(lines) + "\n").encode()
    if check:
        if csv.read_bytes() != raw:
            raise ValueError("different rotated bounds")
    else:
        with csv.open("xb") as stream:
            stream.write(raw)
    report["csv"] = hashlib.sha256(raw).hexdigest()
    write(report, output, check)


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("six", type=Path)
    cli.add_argument("work", type=Path)
    cli.add_argument("output", type=Path)
    cli.add_argument("--depth", type=int, choices=range(4, 8), default=6)
    cli.add_argument("--check", action="store_true")
    args = cli.parse_args()
    run(args.six, args.work, args.output, args.depth, args.check)
