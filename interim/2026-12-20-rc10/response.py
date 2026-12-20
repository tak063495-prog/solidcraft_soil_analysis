"""Compare independent, work-controlled load trials from one committed prefix."""

import sys

import numpy as np
from arc import F, Path, Solver, project, read, require, start, trial


def run(work):
    m = Solver()
    q, _, f = read(m, work / "baseA.npz")
    base = start(m, work / "deep.npz", 122)
    require(f == F and q[55] > base.load == (q[54] + q[55]) / 2, "prefix")
    local = base.predictor(q[55], 1)
    step = q[55] - base.load
    ref = m.load @ local
    require(ref > 0, "expected positive reference work")
    gauge = m.load / ref
    history = []
    for tick in range(3, 82):
        x = tick / 32
        p = base.load + step * x
        v = local * x
        if history:
            t0, p0, v0 = history[-1]
            slope = v0 / t0
            dp = (p0 - base.load) / t0
            if len(history) > 1:
                t1, p1, v1 = history[-2]
                slope = (v0 - v1) / (t0 - t1)
                dp = (p0 - p1) / (t0 - t1)
            v = v0 + (x - t0) * slope
            p = p0 + (x - t0) * dp
        result = project(m, base, v, p, gauge, x, 24)
        if result is None:
            result = project(m, base, local * x, base.load + x * step, gauge, x, 24)
        if result is None:
            continue
        v, p, k = result
        print("candidate", tick, p, k, m.iterations, flush=True)
        if not base.load < p <= q[55]:
            if p < base.load and len(history) > 15:
                break
            continue
        row = trial(m, base, p, v, 5)
        require(row is not None, "different law")
        delta = row.hist[-1] - base.hist[-1]
        require(abs(gauge @ delta - x) < 1e-9, "changed work")
        history.append((x, p, delta))
        print("ok", tick, p, x * ref, np.max(abs(delta)), row.rows[-1][1], flush=True)
    require(len(history) > 2, "insufficient trials")
    with (work / "responses.npz").open("xb") as fp:
        np.savez_compressed(
            fp,
            ticks=[round(x * 32) for x, _, _ in history],
            load=[p for _, p, _ in history],
            du=np.array([v for _, _, v in history]),
        )
    print("finished", len(history), max(p for _, p, _ in history), flush=True)


if __name__ == "__main__":
    run(Path(sys.argv[1]))
