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
START, RESUME = 1039, 2002
HOT, EXTRA = 2048, 2
QUARTER = N // 4
BASE = SHIFT.with_name("energy-8.json")
LOCAL = BASE.with_name("energy-local.json")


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


def selected(cur, indices):
    """Reproduce the selected d8 rows in their original order, then split twice."""
    coarse = subdivide(cur, DEPTH - COARSE - 2)
    groups, inverse = np.unique(indices // 16, return_inverse=True)
    parents = subdivide(coarse[groups], 2)[16 * inverse + indices % 16]
    return subdivide(parents, EXTRA)


def reclose(frames, stop, indices=None):
    """Replay the open boundaries from the original coefficients on a fixed mesh."""
    n = N if indices is None else len(indices) * 4**EXTRA
    width = DEPTH + 1 if indices is None else DEPTH + EXTRA + 1
    local = elastic = zero = np.zeros(n, dtype=np.int64)
    z = np.zeros((n, 2), dtype=np.int64)
    offset = z, z
    previous = None
    for i in (*range(START, OPEN + 1), *range(RESUME, CLOSE + 1)):
        if stop.exists():
            raise InterruptedError("stop before next reclosure frame")
        cur = frames[i]
        fine = (
            subdivide(cur, DEPTH - COARSE)
            if indices is None
            else selected(cur, indices)
        )
        if i == START:
            travel = jump(fine, width)
        elif i == RESUME:
            j = jump(fine, width)
            offset = minus(travel, j)
            local = norm(j)
        else:
            travel, offset, delta = shift(previous, fine, width, travel, offset)
            if i > RESUME:
                (_, elastic, _, local), _ = advance(
                    previous,
                    fine,
                    width,
                    (zero, elastic, zero, local),
                    signed_travel_bound=delta,
                )
        previous = fine
    return norm(offset), local, record(travel, offset, elastic, local, 0)[0][:2]


def tighten(rms, ceiling, indices, children, envelopes):
    """Return a d8 sum of squares and pointwise envelope after local splitting."""
    count = 4**EXTRA
    if (
        children.dtype != np.int64
        or children.min() < 0
        or int(children.max()) ** 2 * count + count - 1 >= 1 << 63
        or len(children) != len(indices) * count
        or np.any(children > envelopes)
        or len(np.unique(indices)) != len(indices)
        or indices.min() < 0
        or indices.max() >= len(rms)
    ):
        raise ValueError("unsafe child bounds")
    # Sum before rounding. A mean bound at the parent is not a pointwise cap.
    mean = ((children**2).reshape(-1, count).sum(1) + count - 1) // count
    original = spatial(rms)
    savings = np.maximum(0, rms[indices] ** 2 - mean)
    pointwise = ceiling.copy()
    pointwise[indices] = np.minimum(
        ceiling[indices], envelopes.reshape(-1, count).max(1)
    )
    return original - sum(map(int, savings)), pointwise


def refine_selected(frames, stop, hot):
    """Bound peak memory while retaining the stable d8 ranking across batches."""
    parts = []
    for start in range(0, len(hot), HOT * 2):
        parts.append(reclose(frames, stop, hot[start : start + HOT * 2])[:2])
    return tuple(np.concatenate(a) for a in zip(*parts, strict=True))


def evaluate(six, side, stop, expected, baseline=None, local_sums=None):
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
    frames = {}
    steps = []
    old = None
    total = np.zeros((2 * 4**COARSE, 15), dtype=np.int64)
    for i in range(1, LAST + 1):
        if i % 8 == 1 and stop.exists():
            raise InterruptedError("stop before next energy block")
        kind, cur = prepare(u[i - 1], v[i - 1], ids, other, ix)
        if i <= START and kind != "closed" or OPEN <= i <= RESUME and kind != "open":
            raise ValueError("unexpected open window")
        if i < START or OPEN < i < RESUME:
            continue
        if i <= CLOSE:
            frames[i] = cur
            if i == CLOSE:
                off, local, state = reclose(frames, stop)
                if kind != "closed" or state != expected:
                    raise ValueError("different reclosure state")
                if baseline is not None:
                    count = HOT if local_sums is None else QUARTER
                    hot = np.argsort(-(off + local), kind="stable")[:count]
                    sub_off, sub_local = refine_selected(frames, stop, hot)
        else:
            if kind != "closed" or not counts(old, cur, COARSE + 1)[0].all():
                raise ValueError("not a single closed step")
            total += energy(cur, COARSE + 1)
            if total.max() >= 1 << 54:
                raise ValueError("energy overflow")
            if i >= FIRST:
                fine_energy = restrict(total, DEPTH - COARSE)
                rms, ceiling = energy_bounds(fine_energy, off, local)
                sq = spatial(rms)
                if baseline is not None:
                    if baseline[side, i] != sq:
                        raise ValueError("different d8 energy")
                    child, cap = energy_bounds(
                        restrict(fine_energy[hot], EXTRA), sub_off, sub_local
                    )
                    if local_sums is not None:
                        end = HOT * 4**EXTRA
                        prior, _ = tighten(
                            rms, ceiling, hot[:HOT], child[:end], cap[:end]
                        )
                        if prior != local_sums[side, i]:
                            raise ValueError("different local energy")
                    sq, ceiling = tighten(rms, ceiling, hot, child, cap)
                check(i, ceiling)
                steps.append((i, sq))
        old = cur
    if set(pending) != {i for i in anchors if not FIRST <= i + 1 <= LAST}:
        raise ValueError("missing sample check")
    return steps, {"records": paths, "probes": 72 * (len(anchors) - len(pending))}


def previous_sums(source):
    csv_file = source.with_suffix(".csv")
    if digest(csv_file) != load(source)["csv"]:
        raise ValueError("changed energy baseline")
    with csv_file.open(encoding="ascii", newline="") as f:
        rows = csv.reader(f)
        if next(rows) != HEADER.split(","):
            raise ValueError("wrong energy header")
        items = [(side, int(i), int(sq)) for side, i, sq in rows]
    if [(side, i) for side, i, _ in items] != [
        (s, j) for s in HASHES for j in range(FIRST, LAST + 1)
    ]:
        raise ValueError("missing or reordered baseline step")
    return {(side, i): sq for side, i, sq in items}


def run(six, work, output, check, refine=False, quarter=False):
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
    baseline = previous_sums(BASE) if refine or quarter else None
    local_sums = previous_sums(LOCAL) if quarter else None
    if baseline is not None:
        report["refinement"] = {
            "parent": digest(LOCAL if quarter else BASE),
            "cells": QUARTER if quarter else HOT,
            "levels": EXTRA,
        }
    for side in HASHES:
        rows, report["sides"][side] = evaluate(
            six, side, stop, saved[side], baseline, local_sums
        )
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
    mode = cli.add_mutually_exclusive_group()
    mode.add_argument("--refine", action="store_true")
    mode.add_argument("--quarter", action="store_true")
    args = cli.parse_args()
    run(args.six, args.work, args.output, args.check, args.refine, args.quarter)
