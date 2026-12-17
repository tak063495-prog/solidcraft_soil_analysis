"""Retry the last reduction increments with an explicit load history."""

import argparse
from pathlib import Path

import numpy as np
from advance import Continuation, require


def retry(path, keep, delta, growth, out, *, target=1.35):
    require(
        0 < delta <= 0.1 and 1 <= growth <= 2 and not out.exists(),
        "invalid step schedule",
    )
    m = Continuation(4, 2)
    m.iterations = 0
    with np.load(path, allow_pickle=False) as a:
        for k in ("coords", "cells", "ids", "load", "free"):
            np.testing.assert_array_equal(a[k], getattr(m, k))
        rows = a["progress"][:keep].tolist()
        u = list(a["u"][:keep])
    require(
        len(u) == keep
        and len(u) >= 2
        and rows[-1][5] < target <= 1.35
        and rows[-1][5] > rows[-2][5] > 1,
        "expected a reduction prefix",
    )
    old = np.zeros_like(u[0])
    s = np.zeros((len(m.w), 4))
    p = 0.0
    f = 1.0
    for row, v in zip(rows, u, strict=True):
        require(
            (p < row[0] <= 1.0 and row[5] == f) or (p == row[0] == 1.0 and row[5] > f),
            "wrong order",
        )
        p, f = row[0], row[5]
        gap, _, s, _, _, _ = m.evaluate(v - old, s, p, f, False)
        require(gap < 1.0e-9, "invalid prefix")
        old = v
    step = delta
    while m.iterations < 630 and f < target and step >= 0.000002:
        t = min(round(f + step, 12), target)
        seed = (u[-1] - u[-2]) * ((t - f) / (f - rows[-2][5]))
        trial = m.newton(seed, s, 1.0, t, [0.0], 36)
        if trial is None:
            print("cut", f, t, m.iterations, flush=True)
            step = (t - f) / 2
            continue
        v = old + trial[0]
        gap, _, s, _, count, dep = m.evaluate(v - old, s, 1.0, t, False)
        require(gap < 1e-9, "cannot commit")
        f = t
        old = v
        rows.append([1.0, gap, count, dep, trial[2], f])
        u.append(v)
        print("commit", len(u), f, m.iterations, flush=True)
        step = min(step * growth, delta)
    np.savez_compressed(
        out,
        coords=m.coords,
        cells=m.cells,
        ids=m.ids,
        load=m.load,
        free=m.free,
        u=np.array(u),
        progress=np.array(rows),
        stress=s,
    )
    if f < target:
        raise SystemExit("stopped before requested factor")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("path", type=Path)
    parser.add_argument("keep", type=int)
    parser.add_argument("delta", type=float)
    parser.add_argument("growth", type=float)
    parser.add_argument("out", type=Path)
    parser.add_argument("--target", type=float, default=1.35)
    retry(**vars(parser.parse_args()))
