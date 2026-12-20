"""Transfer a predictor from another equilibrated history at the same load.

Interpolated stresses are never committed. Recompute the final increment
from the actual equilibrium prefix, still requiring each prescribed midpoint.
"""

import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "2026-12-20-rc10"))
from arc import F, Solver, plane, read, require, schedule, start, trial, write


def transfer(work, mode):
    m = Solver()
    m.iterations = 0
    q, h, f = read(m, work / "baseA.npz")
    src = start(m, work / "baseA.npz", 55)
    dst = start(m, work / "deep.npz", 124)
    schedule_all = schedule(q, set(range(1, len(q))))
    require(
        f == F
        and dst.load == src.load == q[55]
        and all(t in {r[0] for r in dst.rows} for t in schedule_all if t <= dst.load),
        "wrong history",
    )
    goal = (q[55] + q[56]) / 2

    def pair(x):
        if mode == 0:
            a, b = x, x
        elif mode == 1:
            a, b = min(1, 2 * x), max(0, 2 * x - 1)
        else:
            a, b = max(0, 2 * x - 1), min(1, 2 * x)
        return (1 - a) * src.stress + a * dst.stress, (1 - b) * q[56] + b * goal

    x = 0.0
    v = h[56] - h[55]
    delta = 1 / 16
    latest = None
    while x < 1 and m.iterations < 700 and delta >= 2**-14:
        t = min(1, x + delta)
        stress, p = pair(t)
        if latest is None:
            seed = v
        else:
            old, prev = latest
            seed = v + (v - prev) * (t - x) / (x - old)
        try:
            z = m.newton(seed, stress, p, F, [0.0], 16)
        except plane.NoReturn:
            z = None
        if z is None:
            delta *= 0.5
            continue
        latest = x, v
        v = z[0]
        x = t
        delta = min(1 / 8, delta * 1.5)
        print("predictor", mode, x, p, m.iterations, flush=True)
    print("stopped", mode, x, m.iterations, flush=True)
    for t in [goal, *[dst.load + (goal - dst.load) * 2.0 ** (-k) for k in range(1, 7)]]:
        new = trial(m, dst, t, v, 32)
        if new is not None:
            break
    if new is None:
        return
    for t in schedule_all:
        if t <= new.load:
            continue
        i = np.searchsorted(q, t)
        raw = (h[i] - h[i - 1]) * (t - new.load) / (q[i] - q[i - 1])
        for seed in (raw, new.predictor(t, 1), new.predictor(t, 5), np.zeros_like(raw)):
            step = trial(m, new, t, seed, 30)
            if step is not None:
                break
        if step is None:
            break
        new = step
    print("actual", mode, new.load, len(new.rows), flush=True)
    write(m, new, work / f"continued-{mode}.npz")


if __name__ == "__main__":
    transfer(Path(sys.argv[1]), int(sys.argv[2]))
