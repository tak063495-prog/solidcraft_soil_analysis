"""Control accumulated closed-contact projection errors using convex P4 majorants."""

import argparse
import csv
import hashlib
from pathlib import Path

import numpy as np
from normal_rational import split
from shift_report import SOURCE as SHIFT
from slip_shift import (
    COARSE,
    HASHES,
    HERE,
    OPEN,
    U,
    accepted,
    advance,
    check_layout,
    counts,
    digest,
    geometry,
    groups,
    jump,
    load,
    minus,
    norm,
    outer,
    prepare,
    probes,
    record,
    shift,
    sources,
    spatial,
    subdivide,
    write,
)

CLOSE = 2013
FIRST, LAST = 3393, 3485
DEPTH = 8
N = 2 * 4**DEPTH
HEADER = "side,step,field_square_sum"


def energy(current, width):
    # Jensen's inequality for (|delta t| + 1.5 |delta p|)^2
    # bounds this function of a P4 field by a P4 scalar polynomial.
    gap = abs(current[:, 0] - current[:, 1]) + width
    g = outer(gap[:, 0], gap[:, 1]) + (3 * gap[:, 2] + 1) // 2
    if g.min() < 0 or g.max() >= 1 << 25:
        raise ValueError("unsafe coefficient")
    return g**2


def restrict(sums, levels):
    if (
        sums.dtype != np.int64
        or sums.shape[1:] != (15,)
        or sums.min() < 0
        or sums.max() >= 1 << 54
    ):
        raise ValueError("unsafe energy")
    operators = split().astype(np.int64).transpose(0, 2, 1)
    if (operators < 0).any() or not (operators.sum(1) == 16).all():
        raise ValueError("wrong restriction")
    for _ in range(levels):
        sums = ((sums[:, None, None, :] @ operators + 15) >> 4).reshape(-1, 15)
    return sums


def root(sq):
    if sq.min() < 0 or sq.max() >= 1 << 58:
        raise ValueError("unsafe radicand")
    v = np.sqrt(sq).astype(np.int64)
    v += v * v < sq
    if (v < 0).any() or (v >= 1 << 30).any() or (v * v < sq).any():
        raise ValueError("uncertified square root")
    return v


def energy_bounds(coeff, offset, local):
    # On each child we integrate the majorant before taking the square
    # root. Use the pointwise maximum only for independent sample checks.
    if max(offset.max(), local.max()) >= 1 << 28 or min(offset.min(), local.min()) < 0:
        raise ValueError("unsafe initial bounds")
    mean = (coeff.sum(1) + 14) // 15
    rms = offset + root(local**2 + mean)
    envelope = offset + root(local**2 + coeff.max(1))
    return rms, envelope


def evaluate(six, side, stop, expected):
    g = geometry()
    clock, _, u, ids, other, ix, *_ = sources(g, side)
    check_layout(g, ids, other, ix)
    paths = {
        "6": digest(six / side / "record.json"),
        "p8": digest(HERE / "traction-history.json"),
    }
    if paths != load(SHIFT)["sides"][side]["records"]:
        raise ValueError("different paths")
    v = accepted(six, side, ix, 6)["u"]
    if len(u) != 4156 or len(v) != 4156:
        raise ValueError("wrong history")
    anchors = groups(clock)["anchors"]
    check, pending = probes(g, side, DEPTH, anchors)
    start = 1039
    resume = 2002
    local = elastic = zero = np.zeros(N, dtype=np.int64)
    z = np.zeros((N, 2), dtype=np.int64)
    offset = z, z
    steps = []
    previous = old = None
    total = np.zeros((2 * 4**COARSE, 15), dtype=np.int64)
    width = DEPTH + 1
    for i in range(1, LAST + 1):
        if i % 8 == 1 and stop.exists():
            raise InterruptedError("stop before next energy block")
        kind, cur = prepare(u[i - 1], v[i - 1], ids, other, ix)
        if i <= start and kind != "closed" or OPEN <= i <= resume and kind != "open":
            raise ValueError("unexpected open window")
        if i < start or OPEN < i < resume:
            continue
        if i <= CLOSE:
            fine = subdivide(cur, DEPTH - COARSE)
            if i == start:
                travel = jump(fine, width)
            elif i == resume:
                j = jump(fine, width)
                offset = minus(travel, j)
                local = norm(j)
            else:
                travel, offset, delta = shift(previous, fine, width, travel, offset)
                if i > resume:
                    (_, elastic, _, local), _ = advance(
                        previous,
                        fine,
                        width,
                        (zero, elastic, zero, local),
                        signed_travel_bound=delta,
                    )
            previous = fine
            if i == CLOSE:
                if (
                    kind != "closed"
                    or record(travel, offset, elastic, local, 0)[0][:2] != expected
                ):
                    raise ValueError("different reclosure state")
                off = norm(offset)
        else:
            if kind != "closed" or not counts(old, cur, COARSE + 1)[0].all():
                raise ValueError("not a single closed step")
            total += energy(cur, COARSE + 1)
            if total.max() >= 1 << 54:
                raise ValueError("energy overflow")
            if i >= FIRST:
                fine_energy = restrict(total, DEPTH - COARSE)
                rms, ceiling = energy_bounds(fine_energy, off, local)
                check(i, ceiling)
                steps.append((i, spatial(rms)))
        old = cur
    if set(pending) != {i for i in anchors if not FIRST <= i + 1 <= LAST}:
        raise ValueError("missing sample check")
    return steps, {"records": paths, "probes": 72 * (len(anchors) - len(pending))}


def run(six, work, output, check):
    stop = work / "stop"
    path = output.with_suffix(".csv")
    if (
        stop.exists()
        or output.suffix != ".json"
        or (not check and (path.exists() or output.exists()))
    ):
        raise ValueError("invalid output")
    src = SHIFT.with_suffix(".csv")
    if digest(src) != load(SHIFT)["csv"]:
        raise ValueError("changed source")
    with src.open(encoding="ascii", newline="") as f:
        saved = {
            r[0]: tuple(map(int, r[2:4])) for r in csv.reader(f) if r[1] == str(CLOSE)
        }
    lines = [HEADER]
    report = {"cells": N, "units_per_metre": U, "source": digest(SHIFT), "sides": {}}
    for side in HASHES:
        rows, report["sides"][side] = evaluate(six, side, stop, saved[side])
        lines.extend(f"{side},{i},{s}" for i, s in rows)
        print(side, rows[0], rows[-1], flush=True)
    raw = ("\n".join(lines) + "\n").encode()
    if check:
        if path.read_bytes() != raw:
            raise ValueError("changed rows")
    else:
        with path.open("xb") as f:
            f.write(raw)
    report["csv"] = hashlib.sha256(raw).hexdigest()
    write(report, output, check)


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("six", type=Path)
    cli.add_argument("work", type=Path)
    cli.add_argument("output", type=Path)
    cli.add_argument("--check", action="store_true")
    args = cli.parse_args()
    run(args.six, args.work, args.output, args.check)
