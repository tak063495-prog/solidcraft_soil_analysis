"""Track small-displacement responses before the large terminal strain increment."""

import sys

import numpy as np
from arc import F, Path, Solver, project, read, require, schedule, start, trial, write


def track(work, keep, mode):
    m = Solver()
    q, u, f = read(m, work / "baseA.npz")
    require(f == F and q[-1] == 1.0, "guide")
    base = start(m, work / "deep.npz", keep)
    grid = schedule(q, set(range(1, len(q))))
    todo = [x for x in grid if x > base.load]
    prefix = f"{mode}{keep}"
    print("start", prefix, base.load, todo[0], flush=True)
    init = base.load
    for iteration in range(40):
        if not todo or m.iterations > 1000:
            break
        t = todo[0]
        i = np.searchsorted(q, t)
        local = base.predictor(t, 1)
        raw = (u[i] - u[i - 1]) * ((t - base.load) / (q[i] - q[i - 1]))
        direction = local if mode in ("local", "work") else raw
        gauge = m.load if mode == "work" else direction
        gauge = gauge / (gauge @ direction)
        radius = min(0.008 / np.linalg.norm(direction), 1.0)
        choices = [
            radius,
            0.55 * radius,
            1.4 * radius,
            0.25 * radius,
            2.0 * radius,
            0.10 * radius,
            3.0 * radius,
            5.0 * radius,
            8.0 * radius,
        ]
        candidates = []
        for k, ratio in enumerate(choices):
            seed = direction * ratio
            p = base.load + ratio * (t - base.load)
            result = project(m, base, seed, p, gauge, ratio, 25)
            if result is None:
                continue
            v, p, n = result
            print("curve", iteration, k, p, n, np.linalg.norm(v), flush=True)
            if p <= base.load + 1.0e-7:
                continue
            if p >= t or t - p < 0.2 * (t - base.load):
                point = trial(m, base, t, v, 24)
                if (
                    point is not None
                    and np.linalg.norm(point.hist[-1] - base.hist[-1]) < 0.05
                ):
                    candidates = [point]
                    break
            if p < t:
                point = trial(m, base, p, v, 8)
                if point is not None:
                    candidates.append(point)
                    if p - base.load > min(0.00035, 0.45 * (t - base.load)):
                        break
            if m.iterations > 1000:
                break
        if not candidates:
            break
        node = max(candidates, key=lambda z: z.load)
        print(
            "ok",
            len(node.rows),
            node.load,
            np.linalg.norm(node.hist[-1] - base.hist[-1]),
            m.iterations,
            flush=True,
        )
        if node.load == t:
            todo.pop(0)
        base = node
    if base.load > init:
        write(m, base, work / f"curve-{prefix}.npz")
    print("end", prefix, base.load, m.iterations, flush=True)


if __name__ == "__main__":
    track(Path(sys.argv[1]), int(sys.argv[2]), sys.argv[3])
