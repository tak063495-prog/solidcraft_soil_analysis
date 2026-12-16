"""Follow a sequence of trial loads with the incoming material state held fixed."""

import argparse
from pathlib import Path

import numpy as np
from advance import Continuation, require


def attempt(m, a):
    f = 1.35
    data, history, u, s = m.prefix(a.prefix, a.keep, f)
    m.iterations = 0
    base = data[-1][0] if data else 0.0
    if len(data) > 1:
        tangent = (u - history[-2]) / (base - data[-2][0])
    else:
        tangent = u / base if base else np.zeros_like(u)
    h = 1 - base
    load = base
    seed = np.zeros_like(u)
    while h >= 1 / 65536 and m.iterations < a.budget:
        target = min(1.0, load + h)
        guess = seed + tangent * (target - load)
        trial = m.newton(guess, s, target, f, [0.0], 40)
        if trial is None:
            h *= 0.5
            print("retry", load, target, m.iterations, flush=True)
            continue
        v, (_, _, _, _, count, strain), j = trial
        print("predictor", load, target, m.iterations, flush=True)
        if target == 1:
            nxt = u + v
            gap, _, stress, _, _, _ = m.evaluate(nxt - u, s, 1.0, f, False)
            require(gap < 1e-9, "unbalanced endpoint")
            data.append([1.0, gap, count, strain, j])
            history.append(nxt)
            np.savez_compressed(
                a.out,
                coords=m.coords,
                cells=m.cells,
                free=m.free,
                load=m.load,
                u=np.array(history),
                progress=np.array(data),
                stress=stress,
                ids=m.ids,
                factor=f,
            )
            return True
        tangent = (v - seed) / (target - load)
        seed = v
        load = target
        h = min(h * 1.5, 1 - load)
    return False


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("out", type=Path)
    p.add_argument("--prefix", type=Path)
    p.add_argument("--keep", type=int, default=0)
    p.add_argument("--budget", type=int, default=600)
    a = p.parse_args()
    if a.out.exists() or (a.keep and not a.prefix):
        p.error("invalid path")
    if not attempt(Continuation(4, 2), a):
        raise SystemExit("no endpoint")
