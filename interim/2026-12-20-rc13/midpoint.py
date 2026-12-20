"""From the original 55th load, retrace equilibria down to its next midpoint.
Do not commit the descending search. Only replay strictly increasing loads.
"""

import sys
from pathlib import Path

import numpy as np
from transfer import F, Solver, read, require, start, trial, write


def trace(work):
    m = Solver()
    q, h, f = read(m, work / "baseA.npz")
    base = start(m, work / "baseA.npz", 55)
    goal = (q[55] + q[56]) / 2
    require(f == F and q[55] == base.load and q[55] < goal < q[56], "loads")
    seed = h[56] - h[55]
    state = trial(m, base, q[56], seed, 15)
    require(state is not None, "failed guide")
    points = [(1.0, state)]
    for t in np.linspace(0.95, 0, 20):
        p = goal + t * (q[56] - goal)
        v = state.hist[-1] - base.hist[-1]
        if len(points) > 1:
            prev = points[-2][1]
            v += (state.hist[-1] - prev.hist[-1]) * (
                (p - state.load) / (state.load - prev.load)
            )
        next_state = trial(m, base, p, v, 30)
        if next_state is None:
            print("failed", t, p, flush=True)
            break
        state = next_state
        points.append((t, state))
        print("independent", t, p, state.rows[-1][1], m.iterations, flush=True)
    if state.load != goal:
        for _, pt in reversed(points):
            mid = trial(m, base, goal, pt.hist[-1] - base.hist[-1], 26)
            if mid is not None:
                state = mid
                break
    if state.load != goal:
        return
    write(m, state, work / "at-mid.npz")
    for i in range(56, len(q)):
        raw = h[i] - h[i - 1]
        for v in (
            h[i] - state.hist[-1],
            raw,
            state.predictor(q[i], 1),
            np.zeros_like(raw),
            state.predictor(q[i], 6),
        ):
            node = trial(m, state, q[i], v, 31)
            if node is not None:
                break
        if node is None:
            break
        state = node
        print("continue", i, state.load, state.rows[-1][1], flush=True)
    if len(state.rows) > 56:
        write(m, state, work / "past-mid.npz")
    print("end", len(state.rows), state.load, flush=True)


if __name__ == "__main__":
    trace(Path(sys.argv[1]))
