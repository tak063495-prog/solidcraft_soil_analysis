"""Check an endpoint comparison matrix before spending time on cubature."""

import argparse
import json
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "2026-12-12-contact-trace"))
import transport_response as tr
from transport_response import c, d


def bracket(op, den):
    if min(op.flat) < 0 or den <= 0:
        raise ValueError("invalid operator")
    vec = np.full(len(op), 10**22, object)
    for _ in range(60):
        nxt = op @ vec
        if max(nxt) <= 0:
            raise ValueError("zero operator")
        vec = (10**22 * nxt) // max(nxt) + 1
    scaled = (op @ vec) * 10**9
    return int(min(scaled // (den * vec))), int(max(tr.up(scaled, den * vec)))


def trial(base, side, step, *, capture=None):
    g = c.geometry()
    _, _, u, ids, other, ix, *_ = c.sources(g, side)
    layout = ids, other, ix
    meta = c.load(c.HERE / "duffy-6/comparison.json")["sides"][side]
    key, path, _ = c.records(base, side, 6, meta, ix, u, np.isnan(g.constraint))
    support = c.Support(ix)
    for j in range(d.STEP, step + 1):
        support.include(*c.coefficients(path[j - 1], *layout)[:2])
    blocks = [d.controls(v, layout) for v in path[d.STEP - 2 : step]]
    paired = tr.paired_response(g, layout, tr.compliance(g, layout)[0])
    masks = tr.pm.grouped_cells(support, tr.DEPTH)[1]
    sign = tr.sr.Signed()
    out, den = tr.operators(
        blocks,
        {step: masks},
        ix,
        paired,
        endpoint=True,
        orthogonal=True,
        frame=True,
        signed_bound=sign,
        local=step >= 869,
    )
    den *= tr.B
    _, op, _, a, b, f, h, *_ = out[step]
    if capture is not None:
        capture(sign.center.copy(), sign.error.copy(), tr.K, tr.B, den)
    low3, high3 = bracket(np.minimum(op, tr.K * sign.bound()), den)
    axis = np.block([[a, f], [b, h]])
    low2, high2 = bracket(axis, den)
    low, high = bracket(op, den)
    return {
        "step": step,
        "side": side,
        "record": key,
        "cells": len(support.cells),
        "signed_lower_ppb": low3,
        "signed_upper_ppb": high3,
        "sliding_patches": sign.count,
        "matrix_lower_ppb": low,
        "matrix_upper_ppb": high,
        "frame_lower_ppb": low2,
        "frame_upper_ppb": high2,
    }


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("base", type=Path)
    p.add_argument("out", type=Path)
    p.add_argument("step", type=int)
    p.add_argument("side", choices=["plus", "minus"])
    a = p.parse_args()
    r = trial(a.base, a.side, a.step)
    with a.out.open("x", encoding="utf8", newline="\n") as f:
        json.dump(r, f, indent=2)
        f.write("\n")
    print(r)
