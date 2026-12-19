"""Partition the squared slip-field error at the negative C-02 increment 864.

Replay both paths independently from the verified sticking state. Never
combine displacements or histories. Each output cell occupies 1/2048
of the two-face contact area. Only scalar error squares are partitioned.
"""

import argparse
import json
import math
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "2026-12-16-convergence"))
import slip_space as sp
from normal_rational import CHILDREN
from radial_integrals import FACES, far, near, stack

LAST = 864
DEPTH = 9


def triangles():
    t = np.asarray(FACES, float)
    for _ in range(sp.BASE):
        t = (np.asarray(CHILDREN, float) @ t[:, None] / 2).reshape(-1, 3, 2)
    return t


def grouped(values, count):
    x = values.reshape(-1, 2 * count)
    if x.dtype != np.int64 or x.min() < 0 or x.max() >= 1 << 30:
        raise ValueError("unsafe component")
    square = x * x
    if int(square.max()) * x.shape[1] < 1 << 63:
        return list(map(int, square.sum(axis=1)))
    return [sum(map(int, row)) for row in square]


def partition(root, key):
    name = key if key == "p8" else int(key)
    _, fields, source = next(sp.inputs(root, "minus", LAST, [name]))
    uncertainty = np.maximum.reduce(
        [fields[j][1] for j in range(sp.FIRST - 1, LAST + 1)]
    )
    width = 1 + math.ceil(int(uncertainty.max()) / sp.EXTRA)
    mask = np.zeros(2 * 4**sp.BASE, bool)
    for j in range(sp.FIRST - 1, LAST + 1):
        mask |= sp.active(fields[j][0] // sp.EXTRA, width)
    keep = np.flatnonzero(mask)
    count = 4 ** (DEPTH - sp.BASE)
    pad = 1 + math.ceil((int(uncertainty[keep].max()) + DEPTH - sp.BASE) / sp.EXTRA)
    totals = [0] * 4
    cells = [[0, 0] for _ in mask]
    signed = np.zeros((2, 2, 2), np.int64)
    for pos in range(0, len(keep), 64):
        ids = keep[pos : pos + 64]
        old = state = None
        for j in range(sp.FIRST - 1, LAST + 1):
            f = sp.narrow(fields[j][0][ids], DEPTH - sp.BASE)
            state = sp.step(f, pad, old, state)
            old = f
        sq, vec = sp.accumulate(state, f, pad)
        signed += vec
        parts = stack(state.x, state.y)
        lo, hi = grouped(near(parts), count), grouped(far(parts), count)
        if [sum(lo), sum(hi)] != list(sq[:2]):
            raise ValueError("inconsistent spatial sum")
        for idx, a, b in zip(ids, lo, hi, strict=True):
            cells[idx] = [a, b]
        totals = [a + b for a, b in zip(totals, sq, strict=True)]
        print(key, pos + len(ids), len(keep), flush=True)
    result = {
        "step": LAST,
        "side": "minus",
        "path": key,
        "source": source,
        "cells": cells,
        "squares": totals,
        "signed_squares": list(sp.squared_totals(signed)),
        "field": sp.interval(*totals),
        "active_parents": len(keep),
        "depth": DEPTH,
        "width": pad,
    }
    return result


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("root", type=Path)
    cli.add_argument("key", choices=("p8", "5"))
    cli.add_argument("dest", type=Path)
    opt = cli.parse_args()
    data = partition(opt.root, opt.key)
    print(data["field"])
    with opt.dest.open("x", encoding="utf8", newline="\n") as f:
        json.dump(data, f, indent=2)
        f.write("\n")
