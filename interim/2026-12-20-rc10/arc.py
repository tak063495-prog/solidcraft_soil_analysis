"""Find equilibria past a difficult turn using a prescribed displacement projection.

Keep the committed material history fixed while tracing candidate loads.
Only accept increasing loads below or at the next mandatory midpoint.
"""

import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "2026-12-20-rc8"))
from turn import F, Solver, plane, read, require, schedule, start, trial, write

# isort: split
from advance import Continuation


def project(m, state, seed, p, gauge, target, limit=45):
    """Eliminate the scalar load correction from the augmented Newton solve.

    D dv - load dp = -res, gauge . (v + dv) = target.
    Stage supplies a trial tangent. The caller repeats the full material
    update on the original stress before counting the candidate.
    """
    v = seed.copy()
    s = state.stress
    best = np.inf
    stale = 0
    for k in range(limit):
        try:
            gap, res, D, bad = Continuation.stage(m, v, s, p, F, 0.0, True)
        except plane.NoReturn:
            return None
        if gap < 2e-10 and bad == 0 and abs(gauge @ v - target) < 1e-9:
            return v, p, k
        if gap < best * 0.96:
            best = gap
            stale = 0
        else:
            stale += 1
        if stale >= 12:
            break
        try:
            factor = m.stiffness(D)
            a, b = factor.solve(np.column_stack((-res, m.load))).T
        except RuntimeError:
            break
        if abs(gauge @ b) < 1.0e-12:
            break
        dp = (target - gauge @ (v + a)) / (gauge @ b)
        dv = a + dp * b
        m.iterations += 1
        for back in range(11):
            h = 2.0 ** (-back)
            u = v + h * dv
            t = p + h * dp
            try:
                step = Continuation.stage(m, u, s, t, F, 0.0, False)[0]
            except plane.NoReturn:
                continue
            if step < gap or (not back and stale < 5 and step < gap * 6):
                v, p = u, t
                break
        else:
            break
    print(
        "stalled", round(target, 5), k, "best", best, "p", p, "tension", bad, flush=True
    )
    return None


def search(work, mode):
    m = Solver()
    q, field, f = read(m, work / "baseA.npz")
    require(f == F and q[-1] == 1.0, "source")
    base = start(m, work / "deep.npz", 124)
    targets = schedule(q, set(range(1, len(q))))
    require(base.load == q[55], "different checkpoint")
    target = min(t for t in targets if t > base.load)
    local = base.predictor(target, 1)
    raw = (field[56] - field[55]) / 2
    if mode == "work":
        gauge = m.load
    elif mode == "local":
        gauge = local
    else:
        gauge = raw
    gauge = gauge / (gauge @ local)
    print("start", base.load, target, mode, flush=True)
    best = base
    current = None
    for ratio in [
        0.01,
        0.05,
        0.20,
        0.5,
        1.0,
        2.0,
        4.0,
        8.0,
        16.0,
        32.0,
        64.0,
        128.0,
        256.0,
    ]:
        if m.iterations > 790:
            break
        if current is None:
            v = ratio * (raw / (gauge @ raw) if mode == "raw" else local)
            p = base.load + ratio * (target - base.load)
        else:
            x, y = current
            scale = ratio / (gauge @ x)
            v = x * scale
            p = base.load + (y - base.load) * scale
        result = project(m, base, v, p, gauge, ratio)
        if result is None:
            continue
        v, p, k = result
        current = v, p
        print("equilibrium", ratio, p, k, m.iterations, flush=True)
        if p > base.load:
            z = trial(m, base, min(target, p), v, 30)
            if z is not None and z.load > best.load:
                best = z
                if best.load == target:
                    break
    if best.load > base.load:
        write(m, best, work / f"arc-{mode}.npz")
    print("end", mode, best.load, m.iterations, flush=True)


if __name__ == "__main__":
    search(Path(sys.argv[1]), sys.argv[2])
