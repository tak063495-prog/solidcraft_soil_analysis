"""Retain all the original loads and midpoints when refining earlier history."""

import argparse
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "2026-12-20-rc10"))
from arc import F, Solver, read, require, schedule, start, trial, write


def search(work, index, mode):
    m = Solver()
    m.iterations = 0
    q, u, f = read(m, work / "baseA.npz")
    req = schedule(q, set(range(1, len(q))))
    src = work / "deep.npz"
    base = start(m, src, index)
    levels, h, _ = read(m, src)
    require(f == F and index in (119, 120, 121) and levels[124] == q[55], "guide")
    with np.load(work / "from-45.npz") as z:
        short = z["u"][-1]
    last = [short, h[124]] if mode else [h[124], short]
    achieved = None
    for k in [8, 4, 12, 2, 14, 6, 10, 1, 15, 3, 13, 5, 11, 7, 9]:
        ratio = k / 16
        current = base
        extra = base.load + ratio * (levels[index + 1] - base.load)
        for i in [index, *range(index + 1, 125)]:
            t = extra if i == index else levels[i]
            ref = h[index] + ratio * (h[index + 1] - h[index]) if i == index else h[i]
            seeds = (
                [v - current.hist[-1] for v in last]
                if i == 124
                else [ref - current.hist[-1]]
            )
            if i <= 122:
                seeds.append(current.predictor(t, 1))
            elif i == 123:
                seeds.append(h[i] - h[i - 1])
            after = None
            for seed in seeds:
                after = trial(m, current, t, seed, 24)
                if after is not None:
                    break
            if after is None:
                break
            current = after
        print(
            "split",
            index,
            k,
            current.load,
            len(current.rows),
            round(current.rows[-1][3], 7),
            m.iterations,
            flush=True,
        )
        if current.load != q[55]:
            continue
        if achieved is None:
            achieved = current
        for t in [x for x in req if x > q[55]]:
            j = np.searchsorted(q, t)
            raw = (u[j] - u[j - 1]) * ((t - current.load) / (q[j] - q[j - 1]))
            for seed in [
                raw,
                current.predictor(t, 5),
                current.predictor(t, 1),
                np.zeros_like(raw),
            ]:
                after = trial(m, current, t, seed, 24)
                if after is not None:
                    break
            if after is None:
                break
            current = after
            if current.load > achieved.load:
                print(
                    "advanced",
                    index,
                    k,
                    current.load,
                    len(current.rows),
                    m.iterations,
                    flush=True,
                )
                achieved = current
                write(
                    m,
                    achieved,
                    work / f"advance-{index}-{mode}-{k}-{len(current.rows)}.npz",
                )
        if current.load == 1 or m.iterations > 1600:
            break
    print("done", index, m.iterations)


if __name__ == "__main__":
    cli = argparse.ArgumentParser()
    cli.add_argument("work", type=Path)
    cli.add_argument("index", type=int)
    cli.add_argument("mode", type=int)
    search(**vars(cli.parse_args()))
