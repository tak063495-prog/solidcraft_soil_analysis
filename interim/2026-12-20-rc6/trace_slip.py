"""Resolve C-02 slip error by load step, projection direction and location.

All splits refer to the same two independently replayed histories on a
fixed partition. The observation area is selected once using the P8
lower bounds at 864, then held fixed across all steps and both paths.
"""

import argparse
import json
import math
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
PRIOR = HERE.parent / "2026-12-20-rc5"
sys.path.insert(0, str(PRIOR))
from local_slip import DEPTH, far, near, sp, stack
from slip_radial import decompose, radius, span, sub, transfer


def area():
    # Tie breaking must agree with the offline viewer.
    case = json.loads((PRIOR / "sectors.json").read_bytes())["p8"]
    cells = case["cells"]
    mask = np.zeros(len(cells), bool)
    low = 0
    for k in sorted(range(len(cells)), key=lambda i: -cells[i][0]):
        low += cells[k][0]
        mask[k] = True
        if low * 10**6 > case["squares"][3]:
            break
    return mask


def sumsq(x):
    if x.size == 0:
        return 0
    if x.dtype != np.int64 or x.min() < 0 or x.max() >= 1 << 30:
        raise ValueError("unsafe component")
    sq = x * x
    if int(sq.max()) * x.size < 1 << 63:
        return int(sq.sum())
    return sum(map(int, sq.ravel()))


def pair(t):
    return [sumsq(near(t)), sumsq(far(t))]


def take(t, mask):
    return t[0][mask], t[1][mask]


def split(state, prev, f, old, width, area_mask):
    a, b = state.a, state.b
    both = (a.margin[0] >= 0) & (b.margin[0] >= 0)
    parts = stack(state.x, state.y)
    before = transfer(prev.a, a, f[:, 0] - old[:, 0], width, prev.x, prev.y)
    update = sub(parts, stack(*before))
    delta = f[:, 0] - f[:, 1]
    along, _ = decompose(a.direction, span(delta[:, :2], width))
    normal = radius(span(delta[:, 2], width))
    total = sp.accumulate(state, f, width)[0]
    return {
        "squares": list(map(int, total)),
        "area": pair(take(parts, area_mask)),
        "outside": pair(take(parts, ~area_mask)),
        "change": pair(update),
        "radial": pair(state.x),
        "transverse": pair(state.y),
        "sliding": pair(take(state.x, both)),
        "sliding_area": pair(take(state.x, both & area_mask)),
        "driver": pair(take(sub(along, normal), both)),
        "tangent_input": pair(take(along, both)),
        "normal_input": pair(take(normal, both)),
        "sliding_cells": [int(both.sum())],
    }


def integrate(base, path, first=852, last=868):
    key = path if path == "p8" else int(path)
    _, fields, source = next(sp.inputs(base, "minus", last, [key]))
    selected = area()
    count = 4 ** (DEPTH - sp.BASE)
    width = np.maximum.reduce([v[1] for v in fields.values()])
    active = np.zeros(len(selected), bool)
    for current, _ in fields.values():
        active |= sp.active(
            current // sp.EXTRA, 1 + math.ceil(int(width.max()) / sp.EXTRA)
        )
    keep = np.flatnonzero(active)
    pad = 1 + math.ceil((int(width[keep].max()) + DEPTH - sp.BASE) / sp.EXTRA)
    totals = {j: {} for j in range(first, last + 1)}
    for pos in range(0, len(keep), 64):
        ids = keep[pos : pos + 64]
        mask = np.repeat(selected[ids], count)
        old = state = None
        for j in range(sp.FIRST - 1, last + 1):
            f = sp.narrow(fields[j][0][ids], DEPTH - sp.BASE)
            advanced = sp.step(f, pad, old, state)
            if j >= first:
                pieces = split(advanced, state, f, old, pad, mask)
                for k, row in pieces.items():
                    acc = totals[j].setdefault(k, [0] * len(row))
                    totals[j][k] = [x + y for x, y in zip(row, acc, strict=True)]
            old, state = f, advanced
        print(path, pos + len(ids), len(keep), flush=True)
    return {
        "source": source,
        "path": path,
        "first": first,
        "last": last,
        "side": "minus",
        "depth": DEPTH,
        "width": pad,
        "active": len(keep),
        "selected": int(selected.sum()),
        "rows": [{"step": k, **v} for k, v in totals.items()],
    }


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("base", type=Path)
    cli.add_argument("path", choices=("p8", "5"))
    cli.add_argument("out", type=Path)
    args = cli.parse_args()
    data = integrate(args.base, args.path)
    with args.out.open("x", encoding="utf8", newline="\n") as f:
        json.dump(data, f, indent=2, allow_nan=False)
        f.write("\n")
