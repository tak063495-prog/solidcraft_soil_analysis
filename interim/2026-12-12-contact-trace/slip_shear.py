"""Enclose the C-02 shear onset using certified local sticking on two fixed paths."""

import argparse
import hashlib
from pathlib import Path

import numpy as np
from slip_disk import PREFIX, V, disk
from slip_history import (
    HASHES,
    HERE,
    ROOT,
    U,
    accepted,
    advance,
    check_layout,
    coefficients,
    cone,
    counts,
    digest,
    endpoint,
    geometry,
    groups,
    load,
    outer,
    probes,
    sources,
    spatial,
    subdivide,
    write,
)

END = 1024
HEADER = "side,step,field_square_sum,norm_sum,common_stick_cells"


def transport(previous, t, width, left, right, single):
    # In compression T=t. Work in smaller integer units for the individual
    # slip boxes, retaining U for the much smaller two-path difference.
    unit = U // V
    low = t.min(2) // unit
    high = (t.max(2) + width + unit - 1) // unit
    if np.any(low[:, 2] < 0):
        raise ValueError("requires closed shear")
    x, y = low[:, :2], high[:, :2]
    r = 3 * low[:, 2:3] // 2
    rmax = (3 * high[:, 2:3] + 1) // 2
    far = np.maximum(abs(left - y), abs(right - x))
    fixed = outer(*far.T) <= r[:, 0]
    # The initial slip belongs to the previous disk. If it belongs to
    # the last as well, it belongs to every linearly interpolated disk.
    # With multiple substeps use the hull of the previous slip and
    # both extreme centers before the last projection.
    start0 = previous[:, :2].min(2) // unit
    start1 = (previous[:, :2].max(2) + width + unit - 1) // unit
    a = np.where(single[:, None], left, np.minimum(left, np.minimum(start0, x)))
    b = np.where(single[:, None], right, np.maximum(right, np.maximum(start1, y)))
    lo, hi = disk(a, b, x, y, r, rmax)
    return (
        np.where(fixed[:, None], left, lo),
        np.where(fixed[:, None], right, hi),
        fixed,
    )


def evaluate(six, side, depth, stop):
    g = geometry()
    clock, _, u, ids, other, ix, *_ = sources(g, side)
    check_layout(g, ids, other, ix)
    keys = {
        "6": digest(six / side / "record.json"),
        "p8": digest(HERE / "traction-history.json"),
    }
    if any(
        load(ROOT / f"travel-{k}-9.json")["sides"][side]["record"] != v
        for k, v in keys.items()
    ):
        raise ValueError("different paths")
    other_u = accepted(six, side, ix, 6)["u"]
    if (
        len(u) != 4156
        or len(other_u) != len(u)
        or not np.array_equal(np.flatnonzero(clock[:, 0] == 1), np.arange(512, END))
    ):
        raise ValueError("different shear clock")
    anchors = groups(clock)["anchors"]
    check, pending = probes(g, side, depth, anchors)
    n = 2 * 4**depth
    zero = np.zeros(n, dtype=np.int64)
    blank = np.zeros((n, 2), dtype=np.int64)
    boxes = [(blank, blank)] * 2
    previous = state = None
    rows = []
    width = depth + 1
    for i, (a, b) in enumerate(zip(u[:END], other_u[:END], strict=True), 1):
        if i % 8 == 0 and stop.exists():
            raise InterruptedError("stop before next shear block")
        pair = [coefficients(v, ids, other, ix) for v in (a, b)]
        if i <= PREFIX:
            if any(cone(p[0])[0] != "inside" for p in pair):
                raise ValueError("unexpected slip before shear onset")
            check(i, zero)
            if i < PREFIX:
                continue
        raw = np.stack([v * U // d for v, d, _ in pair], axis=1)
        if any(abs(k) > 1 << 37 for k in raw.flat):
            raise ValueError("unsafe coefficients")
        current = subdivide(raw.astype(np.int64), depth)
        if current[:, :, 2].min() < 0:
            raise ValueError("open cell on shear path")
        dt, _ = endpoint(current, width)
        if previous is None:
            state = dt, dt, zero, zero
        else:
            single, _ = counts(previous, current, width)
            fixed = np.ones(n, dtype=bool)
            for j in (0, 1):
                lo, hi, still = transport(
                    previous[:, j], current[:, j], width, *boxes[j], single
                )
                boxes[j] = lo, hi
                fixed &= still
            (_, elastic, offset, local), _ = advance(previous, current, width, state)
            if offset.any():
                raise ValueError("changed closed travel offset")
            local = np.where(fixed, np.minimum(state[-1], local), local)
            elastic = np.minimum(elastic, local + dt)
            state = dt, elastic, offset, local
            check(i, local)
            rows.append((i, spatial(local), int(local.sum()), int(fixed.sum())))
        previous = current
    if set(pending) != {k for k in anchors if k >= END}:
        raise ValueError("missing shear observations")
    return rows, {"records": keys, "probes": 72 * (448 - len(pending))}


def run(six, work, output, depth, check):
    csv = output.with_suffix(".csv")
    if output.suffix != ".json" or (not check and (output.exists() or csv.exists())):
        raise ValueError("invalid output")
    stop = work / "stop"
    lines = [HEADER]
    report = {"cells": 2 * 4**depth, "units_per_metre": U, "sides": {}}
    for side in HASHES:
        rows, report["sides"][side] = evaluate(six, side, depth, stop)
        print(side, rows[0], rows[-1], flush=True)
        for row in rows:
            lines.append(",".join(map(str, (side, *row))))
    raw = ("\n".join(lines) + "\n").encode()
    if check:
        if csv.read_bytes() != raw:
            raise ValueError("different shear bounds")
    else:
        with csv.open("xb") as f:
            f.write(raw)
    report["csv"] = hashlib.sha256(raw).hexdigest()
    write(report, output, check)


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("six", type=Path)
    cli.add_argument("work", type=Path)
    cli.add_argument("output", type=Path)
    cli.add_argument("--depth", type=int, choices=range(3, 7), default=5)
    cli.add_argument("--check", action="store_true")
    run(**vars(cli.parse_args()))
