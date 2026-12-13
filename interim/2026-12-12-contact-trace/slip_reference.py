"""Bound the signed integral of the reference by enclosing the elastic vector."""

import argparse
import math
from pathlib import Path
from tempfile import TemporaryDirectory

import numpy as np
from slip_history import (
    HASHES,
    ROOT,
    SINGLE,
    UNIT,
    U,
    accepted,
    build,
    check_layout,
    coefficients,
    digest,
    geometry,
    integrate,
    load,
    outer,
    ref_lower,
    sources,
    subdivide,
    write,
)


def upper_component(x, near, far, low, high):
    """Outward upper endpoint for projection on an uncertain disk."""
    if (
        np.any(near < 0)
        or np.any(near > far)
        or np.any(low < 0)
        or np.any(high < low)
        or np.any(high >= 1 << 30)
    ):
        raise ValueError("invalid disk bounds")
    # Projection is monotone in its own component. A positive upper
    # endpoint is greatest for the nearest other component, largest disk.
    v = abs(x)
    length = outer(v, np.where(x >= 0, near, far))
    # Subtracting one from the ceiling is a safe lower bound, including
    # exact squares. For a nonzero integer component use at least 1.
    den = np.maximum(length - 1, 1)
    largest = np.minimum(v, (v * high + den - 1) // den)
    smallest = np.minimum(v, v * low // np.maximum(length, 1))
    return np.where(x >= 0, largest, -smallest)


def project(a, b, r0, r1):
    if np.any(a > b):
        raise ValueError("empty rectangle")
    far = np.maximum(abs(a), abs(b))[:, ::-1]
    near = np.maximum(0, np.maximum(a, -b))[:, ::-1]
    low = -upper_component(-a, near, far, r0, r1)
    high = upper_component(b, near, far, r0, r1)
    return low, high


def advance(old, new, low, high, width):
    # The prior elastic state lies within the previous radius. On a
    # straight compression path, all subincrements use the full increment
    # proportion. If one step cannot be proved, keep the whole disk.
    change = new - old
    lo = new[:, 2].min(axis=1)
    hi = new[:, 2].max(axis=1) + width
    lower = 3 * np.maximum(0, lo[:, None]) // 2
    upper = (3 * np.maximum(0, hi[:, None]) + 1) // 2
    closed = (lo >= 0) & (old[:, 2].min(axis=1) >= 0)
    lengths = np.minimum(SINGLE + 1, abs(change).max(axis=2) + width)
    one = (lengths**2).sum(axis=1) <= SINGLE**2
    good = closed & one
    left = low + change[:, :2].min(axis=2) - width
    right = high + change[:, :2].max(axis=2) + width
    a, b = project(left, right, lower, upper)
    return np.where(good[:, None], a, -upper), np.where(good[:, None], b, upper)


def floor(box, a, b):
    # Each subtriangle has area 1/n. Subtract the enclosure of mean E
    # from mean T without an intermediate division.
    n = len(a)
    if np.any(a > b) or any(x > y for x, y in box) or n > 8192:
        raise ValueError("invalid mean enclosure")
    factor = UNIT // U
    square = 0
    for (x, y), lo, hi in zip(box, a.sum(axis=0), b.sum(axis=0), strict=True):
        first = x * n - int(hi) * factor
        last = y * n - int(lo) * factor
        square += max(0, first, -last) ** 2
    return math.isqrt(square) // (factor * n)


def evaluate(data, means, depth, stop):
    n = 2 * 4**depth
    prev = np.zeros((n, 3, 15), dtype=np.int64)
    low = high = np.zeros((n, 2), dtype=np.int64)
    rows = []
    for i, (record, box) in enumerate(zip(data, means, strict=True), 1):
        if i % 32 == 1 and stop.exists():
            raise InterruptedError("stopped during reference enclosure")
        if i <= 829:
            rows.append((0, 0))
            continue
        v, d, _ = record
        raw = v * U // d
        if any(abs(k) > 1 << 37 for k in raw.flat):
            raise ValueError("coefficient overflow")
        now = subdivide(np.stack((raw, raw), axis=1).astype(np.int64), depth)[:, 0]
        if i == 830:
            radius = (
                3 * np.maximum(0, now[:, 2].max(axis=1, keepdims=True) + depth + 1) + 1
            ) // 2
            low, high = (
                np.broadcast_to(-radius, (n, 2)),
                np.broadcast_to(radius, (n, 2)),
            )
        else:
            low, high = advance(prev, now, low, high, depth + 1)
        rows.append((ref_lower(box, record), floor(box, low, high)))
        prev = now
    return rows


def run(six, work, depth, check):
    stop = work / "stop"
    if stop.exists():
        raise InterruptedError("stop requested")
    work.mkdir(parents=True, exist_ok=True)
    csv = ROOT / f"reference-{depth}.csv"
    report = csv.with_suffix(".json")
    if not check and (report.exists() or csv.exists()):
        raise ValueError("existing report")
    lines = ["side,step,radius_lower,projection_lower"]
    out = {"cells": 2 * 4**depth, "units_per_metre": U, "sides": {}}
    g = geometry()
    with TemporaryDirectory(dir=work) as tmp:
        exe, out["integration_source"] = build(Path(tmp))
        for side in HASHES:
            clock, _, _, ids, other, ix, *_ = sources(g, side)
            check_layout(g, ids, other, ix)
            source = digest(six / side / "record.json")
            if source != load(ROOT / "travel-6-9.json")["sides"][side]["record"]:
                raise ValueError("unexpected trajectory")
            data = []
            for i, v in enumerate(accepted(six, side, ix, 6)["u"]):
                if i % 128 == 0 and stop.exists():
                    raise InterruptedError("stopped during polynomial conversion")
                data.append(coefficients(v, ids, other, ix))
            if len(data) != 4156 or len(clock) != len(data):
                raise ValueError("incomplete reference")
            means, *_ = integrate(exe, 6, data, stop)
            table = evaluate(data, means, depth, stop)
            for i, (a, b) in enumerate(table, 1):
                lines.append(f"{side},{i},{a},{b}")
            out["sides"][side] = {
                "record": source,
                "improved": sum(a < b for a, b in table),
                "positive": sum(max(a, b) > 0 for a, b in table),
            }
    raw = ("\n".join(lines) + "\n").encode()
    if check:
        if csv.read_bytes() != raw:
            raise ValueError("reference changed")
    else:
        with csv.open("xb") as f:
            f.write(raw)
    out["csv"] = digest(csv)
    write(out, report, check)
    print(out["sides"])


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("six", type=Path)
    cli.add_argument("work", type=Path)
    cli.add_argument("--depth", type=int, choices=range(2, 6), default=3)
    cli.add_argument("--check", action="store_true")
    run(**vars(cli.parse_args()))
