"""Nested full-strength paths. Use coarse displacements only as Newton seeds."""

import argparse
import itertools
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "2026-12-16-refinement"))
from advance import Continuation, require


def grid(points, divisions):
    require(
        divisions >= 2 and points[0] == 1 and np.all(np.diff(points) > 0), "bad knots"
    )
    for i, (a, b) in enumerate(itertools.pairwise(points)):
        for j in range(1, divisions + 1):
            yield i, b if j == divisions else a + (b - a) * j / divisions


def run(
    path,
    out,
    divisions,
    limit=25,
    cuts=3,
    strategy="guide",
    budget=1400,
    restart=None,
    at=1.0,
    split_until=None,
):
    require(not out.exists() and out.suffix == ".npz", "choose new npz")
    m = Continuation(4, 2)
    m.iterations = 0
    with np.load(path, allow_pickle=False) as a:
        for k in ("coords", "cells", "ids", "load", "free"):
            np.testing.assert_array_equal(a[k], getattr(m, k))
        rows, values = a["progress"], a["u"]
        require(
            rows.shape == (len(values), 6) and "partitions" not in a,
            "expected staged history",
        )
    n = np.count_nonzero(rows[:, 5] == 1.0)
    require(
        0 < n < len(rows)
        and (rows[:n, 5] == 1.0).all()
        and np.all(np.diff(rows[:n, 0], prepend=0) > 0)
        and (rows[n - 1 :, 0] == 1.0).all(),
        "invalid gravity",
    )
    knots = rows[n - 1 :, 5]
    slope = np.diff(values[n - 1 :], axis=0) / np.diff(knots)[:, None]
    s = np.zeros((len(m.w), 4))
    u = np.zeros_like(values[0])
    data, history = rows[:n].tolist(), list(values[:n])
    if restart is not None:
        with np.load(restart, allow_pickle=False) as prev:
            for key in ("coords", "cells", "ids", "load", "free"):
                np.testing.assert_array_equal(prev[key], getattr(m, key))
            r, h = prev["progress"], prev["u"]
        np.testing.assert_array_equal(r[:n], rows[:n])
        np.testing.assert_array_equal(h[:n], values[:n])
        which = np.flatnonzero(r[:, 5] == at)
        require(
            at in knots[1:-1]
            and len(which) == 1
            and (r[n:, 0] == 1).all()
            and np.all(np.diff(r[n - 1 :, 5]) > 0),
            "invalid restart",
        )
        k = which.item() + 1
        required = [f for _, f in grid(knots, divisions) if f <= at]
        require(np.isin(required, r[n:k, 5]).all(), "missing prior knot")
        data, history = r[:k].tolist(), list(h[:k])
    else:
        require(at == 1.0, "missing prefix")
    for row, v in zip(data, history, strict=True):
        gap, _, s, _, _, _ = m.evaluate(v - u, s, row[0], row[5], False)
        require(gap < 1e-9, "invalid prefix")
        u = v

    def save():
        np.savez_compressed(
            out,
            coords=m.coords,
            cells=m.cells,
            ids=m.ids,
            load=m.load,
            free=m.free,
            progress=np.array(data),
            u=np.array(history),
            stress=s,
        )

    def advance(i, target, depth):
        nonlocal s, u
        f = data[-1][5]
        require(f < target, "zero step")
        dt = target - f
        guided = slope[i] * dt
        pred = (
            (u - history[-2]) * (dt / (f - data[-2][5]))
            if f > 1.0
            else np.zeros_like(u)
        )
        seeds = [
            ("guide", guided),
            ("secant", pred),
            ("total", values[n - 1 + i] + slope[i] * (target - knots[i]) - u),
        ]
        if strategy == "secant":
            seeds[0], seeds[1] = seeds[1], seeds[0]
        for kind, seed in seeds:
            if m.iterations >= budget:
                return False
            trial = m.newton(seed, s, 1.0, target, [0.0], limit)
            if trial is None:
                print("retry", f, target, kind, m.iterations, flush=True)
                continue
            v = u + trial[0]
            gap, _, stress, _, count, dep = m.evaluate(v - u, s, 1.0, target, False)
            require(gap < 1e-9, "unbalanced cumulative displacement")
            s, u = stress, v
            data.append([1.0, gap, count, dep, trial[2], target])
            history.append(v)
            print("ok", len(data), target, kind, depth, m.iterations, gap, flush=True)
            return True
        return (
            depth < cuts
            and advance(i, f + dt / 2, depth + 1)
            and advance(i, target, depth + 1)
        )

    if split_until is not None:
        require(
            at < split_until <= knots[-1] and split_until in knots,
            "invalid split interval",
        )
    for i, target in grid(knots, divisions):
        if target <= at:
            continue
        if split_until is not None and target <= split_until:
            middle = data[-1][5] + (target - data[-1][5]) / 2
            if not advance(i, middle, 0):
                save()
                raise SystemExit(f"last converged F = {data[-1][5]}")
        if not advance(i, target, 0):
            save()
            raise SystemExit(f"last converged F = {data[-1][5]}")
    save()


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("path", type=Path)
    p.add_argument("out", type=Path)
    p.add_argument("divisions", type=int)
    p.add_argument("--strategy", choices=["guide", "secant"], default="guide")
    p.add_argument("--cuts", type=int, default=3)
    p.add_argument("--restart", type=Path)
    p.add_argument("--split-until", type=float)
    p.add_argument("--at", type=float, default=1.0)
    p.add_argument("--budget", type=int, default=1400)
    run(**vars(p.parse_args()))
