"""Use elastic blending solely to predict the next exact equilibrium.

A step can be saved only after the unmodified zero-dilation material law
passes its original tolerance at the prescribed fixed strength and load.
"""

import argparse

import numpy as np
from turn import F, Solver, plane, read, require, schedule, start, trial, write

# isort: split
from advance import Continuation


class Predictor(Solver):
    def stage(self, *args):
        return Continuation.stage(self, *args)


def approach(m, base, t, seed, floor=2**-11):
    a = 0.22
    step = 0.1
    best = None
    primary = seed
    slope = 0.0
    for _ in range(23):
        if best is not None:
            a = max(0, best - step)
            seed = primary + slope * (a - best)
        try:
            answer = m.iterate(seed, base.stress, t, F, [a], 15)
        except plane.NoReturn:
            answer = None
        if answer is None:
            if best is None:
                return None
            step /= 2
            if step < floor:
                break
        elif a == 0:
            return trial(m, base, t, answer[0], 6)
        else:
            if best is not None:
                slope = (answer[0] - primary) / (a - best)
            best, primary = a, answer[0]
            step = min(a, step * 1.5)
    if best is not None:
        print("blend", t, best, m.iterations, flush=True)
        for v in (primary, primary - best * slope):
            z = trial(m, base, t, v, 21)
            if z is not None:
                return z
    return None


def run(source, prefix, out, keep, budget, split, cut):
    m = Predictor()
    q, h, f = read(m, source)
    require(f == F and q[-1] == 1.0, "invalid source")
    goals = schedule(q, set(range(1, len(q))))
    base = start(m, prefix, keep)
    seen = {row[0] for row in base.rows}
    require(all(t in seen or t > base.load for t in goals), "different prefix")
    todo = [t for t in goals if t > base.load]
    if split:
        todo.insert(0, (base.load + todo[0]) / 2)
    while todo and m.iterations < budget:
        t = todo[0]
        j = np.searchsorted(q, t)
        v = (h[j] - h[j - 1]) * ((t - base.load) / (q[j] - q[j - 1]))
        result = None
        for index, seed in enumerate((v, base.predictor(t, 1))):
            result = trial(m, base, t, seed, 19)
            if result is not None:
                break
        if result is None:
            result = approach(m, base, t, v)
            index = 2
        if result is not None:
            base = result
            todo.pop(0)
            print("ok", len(base.rows), t, index, m.iterations, flush=True)
        else:
            print("cut", base.load, t, m.iterations, flush=True)
            dt = (t - base.load) / cut
            if dt < 2**-20:
                break
            todo.insert(0, base.load + dt)
    write(m, base, out)
    print("end", base.load, len(base.rows))


if __name__ == "__main__":
    from pathlib import Path

    cli = argparse.ArgumentParser()
    for arg in ("source", "prefix", "out"):
        cli.add_argument(arg, type=Path)
    cli.add_argument("--keep", type=int, required=True)
    cli.add_argument("--budget", type=int, default=850)
    cli.add_argument("--cut", type=int, default=3, choices=(2, 3, 4))
    cli.add_argument("--split", action="store_true")
    run(**vars(cli.parse_args()))
