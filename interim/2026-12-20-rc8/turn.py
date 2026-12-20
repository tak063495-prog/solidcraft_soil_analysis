"""Re-equilibrate mandatory midpoint loads using several displacement predictors."""

import argparse
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "2026-12-20-rc7"))
from segments import schedule
from vary import F, Solver, State, plane, probe, read, require, write


def start(m, source, n):
    rows, h, _, stress = m.prefix(source, n, F)
    return State(rows, h, stress)


def predict(base, q, u, target):
    i = np.searchsorted(q, target)
    local = base.predictor(target, 1)
    broad = base.predictor(target, min(5, len(base.hist) - 1))
    delta = (u[i] - u[i - 1]) / (q[i] - q[i - 1])
    now = base.hist[-1]
    guide = u[i] + (target - q[i]) * delta
    raw = delta * (target - base.load)
    yield from [
        ("raw", raw),
        ("local", local),
        ("wide", broad),
        ("total", guide - now),
        ("amplify", 4 * raw),
        ("reverse", -raw),
        ("reduced", raw * 0.05),
        ("over", 10 * local),
        ("secant", 2 * local - broad),
    ]


def trial(m, base, t, seed, limit=21):
    try:
        return probe(m, base, t, seed, limit)
    except plane.NoReturn:
        return None


def follow(source, prefix, keep, dest, limit, budget):
    m = Solver()
    m.iterations = 0
    q, u, f = read(m, source)
    require(f == F and q[-1] == 1.0, "factor")
    targets = schedule(q, set(range(1, len(q))))
    state = start(m, prefix, keep)
    seen = {row[0] for row in state.rows}
    require(all(t > state.load or t in seen for t in targets), "prefix")
    todo = [t for t in targets if t > state.load]
    while todo and m.iterations < budget:
        t = todo[0]
        for name, v in predict(state, q, u, t):
            next_state = trial(m, state, t, v, limit)
            print("try", state.load, t, name, m.iterations, flush=True)
            if next_state is not None:
                print("ok", len(next_state.rows), t, next_state.rows[-1][1], flush=True)
                state = next_state
                todo.pop(0)
                break
            if m.iterations >= budget:
                break
        else:
            if t - state.load < 2**-17:
                break
            todo.insert(0, (state.load + t) / 2)
    write(m, state, dest)
    print("finished", len(state.rows), state.load, flush=True)


if __name__ == "__main__":
    cli = argparse.ArgumentParser()
    for key in ("source", "prefix", "dest"):
        cli.add_argument(key, type=Path)
    cli.add_argument("--keep", type=int, default=122)
    cli.add_argument("--limit", type=int, default=21)
    cli.add_argument("--budget", type=int, default=540)
    follow(**vars(cli.parse_args()))
