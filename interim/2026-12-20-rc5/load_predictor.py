"""Predict equilibrium from another verified path without transferring stress."""

import argparse
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "2026-12-17-rc3"))
from cross import Crossing, require


def sample(q, u, t):
    require(q[0] == 0 and q[-1] == 1 and 0 <= t <= 1, "invalid interpolation")
    k = max(1, np.searchsorted(q, t))
    a = (t - q[k - 1]) / (q[k] - q[k - 1])
    return u[k - 1] * (1 - a) + u[k] * a


def read(m, path):
    with np.load(path, allow_pickle=False) as z:
        for key in ("coords", "cells", "free", "load", "ids"):
            np.testing.assert_array_equal(getattr(m, key), z[key])
        levels = z["progress"][:, 0]
        u = z["u"]
        require(
            str(z["diagonal"]) == "original"
            and not bool(z["midpoints"])
            and 0 < len(levels) == len(u)
            and np.isfinite(u).all()
            and np.all(np.diff(levels, prepend=0) > 0)
            and levels[-1] <= 1,
            "invalid path",
        )
        return (
            np.r_[0.0, levels],
            np.vstack((np.zeros_like(m.load), u)),
            float(z["factor"]),
        )


def solve(src, guide, out, keep, budget, schedule=None, bias=0.0, cut=2):
    require(
        not out.exists()
        and out.suffix == ".npz"
        and cut in (2, 3, 4)
        and budget > 0
        and np.isfinite(bias),
        "invalid output or controls",
    )
    m = Crossing(4, 2)
    m.iterations = 0
    levels, _, F = read(m, src)
    q, h, _ = read(m, guide)
    require(
        F in (1.34, 1.35) and q[-1] == 1 and 2 <= keep < len(levels),
        "invalid strength, guide or prefix",
    )
    rows, history, u, s = m.prefix(src, keep, F)
    p = rows[-1][0]
    targets = [1.0]
    if schedule:
        a, _, f = read(m, schedule)
        require(f == F and a[-1] == 1, "different strength")
        knots = set(levels[: keep + 1])
        grid = np.column_stack(((a[1:] + a[:-1]) / 2, a[1:])).ravel()
        require(all(t > p or t in knots for t in grid), "missing prefix target")
        targets = [t for t in grid if t > p]
    cap = 1 / 64 if schedule else 1 / 16
    require(
        0 < max(np.diff(levels[: keep + 1])) <= cap
        and max(np.diff(targets, prepend=p)) <= cap,
        "large increment",
    )
    while targets and m.iterations < budget:
        t = targets[0]
        old = sample(q, h, p)
        ext = sample(q, h, t) - old
        local = (u - history[-2]) * ((t - p) / (p - rows[-2][0]))
        for i, seed in enumerate((ext + bias * (old - u), local)):
            got = m.newton(seed, s, t, F, [0.0], 29)
            if got is not None:
                break
        if got is None:
            print("cut", p, t, m.iterations, flush=True)
            if (t - p) / 2 < 1 / 1048576:
                break
            targets.insert(
                0, p + (t - p) / (cut if (t - p) / cut >= 1 / 1048576 else 2)
            )
            continue
        v, _, its = got
        y = u + v
        gap, _, stress, _, count, strain = m.evaluate(y - u, s, t, F, False)
        require(0 < t - p <= cap and gap < 1e-9, "failed total-displacement replay")
        history.append(y)
        rows.append([t, gap, count, strain, its])
        u, s, p = y, stress, targets.pop(0)
        print("accepted", len(rows), p, gap, i, m.iterations, flush=True)
    with out.open("xb") as f:
        np.savez_compressed(
            f,
            coords=m.coords,
            cells=m.cells,
            free=m.free,
            ids=m.ids,
            load=m.load,
            u=history,
            progress=rows,
            stress=s,
            factor=F,
            diagonal="original",
            midpoints=False,
        )
    if p != 1:
        raise SystemExit("incomplete path")


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    for key in ("src", "guide", "out"):
        cli.add_argument(key, type=Path)
    cli.add_argument("keep", type=int)
    cli.add_argument("--budget", type=int, default=980)
    cli.add_argument("--schedule", type=Path)
    cli.add_argument("--bias", type=float, default=0.0)
    cli.add_argument("--cut", type=int, default=2)
    solve(**vars(cli.parse_args()))
