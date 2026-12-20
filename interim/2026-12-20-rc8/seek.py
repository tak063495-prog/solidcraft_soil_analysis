"""Look for a larger admissible cutback before the next mandatory midpoint.

Keep the prefix stress unchanged between trials. Overshooting and failed
trials make no contribution to the material history.
"""

import argparse
from pathlib import Path

from turn import F, Solver, read, require, start, trial, write


def search(src, prior, keep, out, budget):
    m = Solver()
    q, _h, f = read(m, src)
    base = start(m, prior, keep)
    goal = q[55]
    require(
        f == F and base.load == (q[54] + goal) / 2 and len(base.hist) == keep,
        "wrong prefix",
    )
    end = read(m, prior)[0][-1]
    best = base
    seen = set()
    width = goal - base.load

    def attempt(node, load, scale):
        nonlocal best
        v = node.predictor(load, 1) * scale
        point = trial(m, node, load, v, 20)
        print(
            "trial", node.load, load, scale, point is not None, m.iterations, flush=True
        )
        if point is not None and point.load > best.load:
            best = point
        return point

    for x in [
        0.49,
        0.46,
        0.45,
        0.445,
        0.44,
        0.43,
        0.42,
        0.41,
        0.4,
        0.39,
        0.38,
        0.37,
        0.35,
        0.32,
        0.29,
        0.23,
        0.15,
        0.1,
    ]:
        if m.iterations >= budget or best.load == goal:
            break
        p = base.load + x * width
        if p in seen:
            continue
        seen.add(p)
        state = attempt(base, p, 1)
        if state is None:
            continue
        for gain in (1.0, 0.55, 0.29, 0.10, 0.03):
            left = max(state.load, best.load, end)
            if left == goal or m.iterations >= budget:
                break
            t = goal if gain == 1 else left + (goal - left) * gain
            if attempt(state, t, 1) is not None:
                break
    if best is base:
        raise ValueError("no admissible load")
    write(m, best, out)
    print("verified", len(best.hist), best.load)


if __name__ == "__main__":
    cli = argparse.ArgumentParser()
    for arg in ("src", "prior", "out"):
        cli.add_argument(arg, type=Path)
    cli.add_argument("--keep", type=int, default=122)
    cli.add_argument("--budget", type=int, default=680)
    search(**vars(cli.parse_args()))
