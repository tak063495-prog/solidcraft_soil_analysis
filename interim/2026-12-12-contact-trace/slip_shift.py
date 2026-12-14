"""Enclose the signed shift from contact loss through reclosure on two C-02 paths."""

import argparse
import hashlib
import math
from pathlib import Path

import numpy as np
from slip_disk import PART, fraction
from slip_history import (
    COARSE,
    HASHES,
    HERE,
    ROOT,
    U,
    accepted,
    advance,
    check_layout,
    coefficients,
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
    strict_open,
    subdivide,
    write,
)

# With our checked input bound, use 20 fractional bits so that even
# a difference of two opposing increments times SCALE fits signed i64.
SCALE = 1 << 20
OPEN = 1050
STOP = 4156
HEADER = "side,step,field_square_sum,signed_sum_upper,uncertain_cells"


def span(poly, width):
    return poly.min(-1) - width, poly.max(-1) + width


def plus(a, b):
    return a[0] + b[0], a[1] + b[1]


def minus(a, b):
    return a[0] - b[1], a[1] - b[0]


def intersect(a, b):
    low = np.maximum(a[0], b[0])
    high = np.minimum(a[1], b[1])
    if np.any(low > high):
        raise ValueError("empty intersection")
    return low, high


def largest(a):
    return np.maximum(abs(a[0]), abs(a[1]))


def norm(a):
    return outer(*largest(a).T)


def product(f, x):
    """Outward-rounded multiplication by a signed interval in SCALE units."""
    lo, hi = f[0][:, None], f[1][:, None]
    left = np.minimum(lo * x[0], hi * x[0])
    right = np.minimum(lo * x[1], hi * x[1])
    low = np.minimum(left, right)
    high = np.maximum(
        np.maximum(lo * x[0], hi * x[0]), np.maximum(lo * x[1], hi * x[1])
    )
    return low // SCALE, (high + SCALE - 1) // SCALE


def duration(p, q, width):
    unit = PART // SCALE
    low = fraction(p.min(1), q.min(1), False)
    high = fraction(p.max(1) + width, q.max(1) + width, True)
    return low // unit, (high + unit - 1) // unit


def signed_fraction(start, end, width):
    """F0-F1. A uniform one-sided normal perturbation moves a zero only so far."""
    p, q = start[:, 0, 2], start[:, 1, 2]
    r, s = end[:, 0, 2], end[:, 1, 2]
    a, b = duration(p, r, width), duration(q, s, width)
    delta0 = span(p - q, width)
    delta1 = span(r - s, width)
    slope0 = span(r - p, width)
    slope1 = span(s - q, width)
    lower = np.maximum.reduce([slope0[0], -slope0[1], slope1[0], -slope1[1]])
    bottom = np.maximum(lower, 1)

    def cap(eps):
        # If the uncertainty is one-sided the duration follows its sign,
        # even when neither slope is separated from zero.
        ratio = (np.minimum(eps, bottom) * SCALE + bottom - 1) // bottom
        return np.where(eps <= 0, 0, np.where(lower <= 0, SCALE, ratio))

    lo = -cap(-np.minimum(delta0[0], delta1[0]))
    hi = cap(np.maximum(delta0[1], delta1[1]))
    h = intersect((lo, hi), minus(a, b))
    # If both gaps cross zero in the same direction, evaluate the
    # difference of the linear gaps at either root. Dividing it by the
    # other absolute slope gives the signed duration difference exactly.
    up = (slope0[0] > 0) & (slope1[0] > 0)
    down = (slope0[1] < 0) & (slope1[1] < 0)
    use = (up | down) & (a[0] > 0) & (a[1] < SCALE) & (b[0] > 0) & (b[1] < SCALE)
    for root, slope in ((a, slope1), (b, slope0)):
        t0 = np.where(up, SCALE - root[1], root[0])
        t1 = np.where(up, SCALE - root[0], root[1])
        den0 = np.maximum(1, np.maximum(slope[0], -slope[1]))
        den1 = np.maximum(1, largest(slope))

        def at(t, index):
            return (SCALE - t) * delta0[index] + t * delta1[index]

        left = np.minimum(at(t0, 0), at(t1, 0))
        right = np.maximum(at(t0, 1), at(t1, 1))
        low = left // np.where(left < 0, den0, den1)
        high = -((-right) // np.where(right > 0, den0, den1))
        h = intersect(h, (np.where(use, low, -SCALE), np.where(use, high, SCALE)))
    return a, b, h


def jump(field, width):
    return span(field[:, 0, :2] - field[:, 1, :2], width)


def shift(start, end, width, travel, offset):
    """Track signed differences of T and A=T-t. Both expansions refer to one location."""
    f, g, h = signed_fraction(start, end, width)
    dx = end[:, 0, :2] - start[:, 0, :2]
    dy = end[:, 1, :2] - start[:, 1, :2]
    diff = span(dx - dy, 2 * width)
    x = product(h, span(dx, width))
    y = product(h, span(dy, width))

    def increment(k):
        a = plus(product((f[0] - k, f[1] - k), diff), y)
        b = plus(product((g[0] - k, g[1] - k), diff), x)
        return intersect(a, b)

    delta = increment(0)
    t = plus(travel, delta)
    a = plus(offset, increment(SCALE))
    j = jump(end, width)
    return intersect(t, plus(a, j)), intersect(a, minus(t, j)), largest(delta)


def integrated(box, rest):
    """Norm of signed sum plus the summed radius; equal-area normalization follows."""
    x, y = (int(v) for v in largest(tuple(v.sum(0) for v in box)))
    sq = x * x + y * y
    root = math.isqrt(sq)
    return root + int(root * root < sq) + int(rest.sum())


def record(travel, offset, elastic, local, ambiguous):
    upper = np.minimum(norm(travel) + elastic, norm(offset) + local)
    square = spatial(upper)
    signed = min(
        int(upper.sum()), integrated(travel, elastic), integrated(offset, local)
    )
    return (square, signed, ambiguous), upper


def prepare(u, v, ids, other, ix):
    pair = [coefficients(r, ids, other, ix) for r in (u, v)]
    kinds = {c[-1] for c in pair}
    if kinds <= {"compression", "zero"}:
        mode = "closed"
    elif kinds == {"open"} and all(strict_open(c[0][:, 2]) for c in pair):
        mode = "open"
    else:
        mode = "mixed"
    raw = np.stack([p * U // d for p, d, _ in pair], axis=1)
    if any(abs(k) > (1 << 37) for k in raw.flat):
        raise ValueError("unsafe coefficients")
    return mode, subdivide(raw.astype(np.int64), COARSE)


def evaluate(six, side, depth, stop):
    g = geometry()
    clock, _, u, ids, other, ix, *_ = sources(g, side)
    check_layout(g, ids, other, ix)
    paths = {
        "6": digest(six / side / "record.json"),
        "p8": digest(HERE / "traction-history.json"),
    }
    if any(
        load(ROOT / f"travel-{k}-9.json")["sides"][side]["record"] != v
        for k, v in paths.items()
    ):
        raise ValueError("different paths")
    v = accepted(six, side, ix, 6)["u"]
    if len(u) != STOP or len(v) != STOP:
        raise ValueError("wrong trajectory length")
    anchors = groups(clock)["anchors"]
    probe, pending = probes(g, side, depth, anchors)
    n = 2 * 4**depth
    zero = np.zeros(n, dtype=np.int64)
    z = np.zeros((n, 2), dtype=np.int64)
    offset = travel = z, z
    elastic = local = zero
    old = fine = None
    before = "closed"
    width = depth + 1
    repeat = 4 ** (depth - COARSE)
    result = []
    first = True
    opened = 0
    frozen = None
    for i, (aa, bb) in enumerate(zip(u, v, strict=True), 1):
        if i % 8 == 0 and stop.exists():
            raise InterruptedError("stop before next shift block")
        kind, cur = prepare(aa, bb, ids, other, ix)
        if first and kind == "closed":
            # T=t holds from zero initial state while contact is everywhere closed.
            old = cur
            continue
        if first:
            if old is None or i > OPEN:
                raise ValueError("missing opening")
            fine = subdivide(old, depth - COARSE)
            travel = jump(fine, width)
            first = False
        prev, fine = fine, None
        if before == kind == "open":
            # Fully open implies S=T and E=0, and no new travel.
            if i < OPEN or not result:
                raise ValueError("unexpected open window")
            row = result[-1]
        elif before == kind == "closed" and counts(old, cur, COARSE + 1)[0].all():
            if i >= OPEN:
                dt, dr = endpoint(cur, COARSE + 1)
                local = outer(local, np.repeat(dt + dr, repeat))
                if frozen is None:
                    frozen = norm(offset), integrated(offset, zero)
                upper = frozen[0] + local
                row = (
                    spatial(upper),
                    min(int(upper.sum()), frozen[1] + int(local.sum())),
                    0,
                )
        else:
            if prev is None:
                prev = subdivide(old, depth - COARSE)
                j = jump(prev, width)
                if before == "closed":
                    travel = plus(offset, j)
                    elastic = local + norm(j)
                elif before == "open":
                    offset = minus(travel, j)
                    elastic, local = zero, norm(j)
                else:
                    raise ValueError("missing mixed state")
            fine = subdivide(cur, depth - COARSE)
            frozen = None
            ambiguous = 0
            travel, offset, delta = shift(prev, fine, width, travel, offset)
            if i > OPEN:
                # Only E and L from this recurrence are used; T and A
                # have their own signed recurrence above.
                state = (zero, elastic, zero, local)
                (_, elastic, _, local), ambiguous = advance(
                    prev, fine, width, state, signed_travel_bound=delta
                )
            if kind == "open":
                opened += 1
                elastic, local = zero, norm(jump(fine, width))
            if i >= OPEN:
                row, upper = record(travel, offset, elastic, local, ambiguous)
        if i == OPEN and kind != "open":
            raise ValueError("first comparison must be fully open")
        if i >= OPEN:
            probe(i, upper)
            result.append(row)
        old, before = cur, kind
    if (
        set(pending) != {k for k in anchors if k < OPEN - 1}
        or len(result) != STOP - OPEN + 1
    ):
        raise ValueError("incomplete comparison")
    return result, {
        "records": paths,
        "probes": 72 * (448 - len(pending)),
        "open_windows": opened,
    }


def run(six, work, output, depth, check):
    csv = output.with_suffix(".csv")
    if output.suffix != ".json" or (not check and (output.exists() or csv.exists())):
        raise ValueError("invalid output pair")
    stop = work / "stop"
    if stop.exists():
        raise InterruptedError("requested stop")
    report = {"cells": 2 * 4**depth, "units_per_metre": U, "depth": depth, "sides": {}}
    lines = [HEADER]
    for side in HASHES:
        rows, report["sides"][side] = evaluate(six, side, depth, stop)
        for i, row in enumerate(rows, OPEN):
            lines.append(",".join(map(str, (side, i, *row))))
        print(side, rows[0], rows[2048 - OPEN], rows[-1], flush=True)
    raw = ("\n".join(lines) + "\n").encode()
    if check:
        if csv.read_bytes() != raw:
            raise ValueError("different shift bounds")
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
    cli.add_argument("--depth", type=int, choices=range(3, 9), default=6)
    cli.add_argument("--check", action="store_true")
    run(**vars(cli.parse_args()))
