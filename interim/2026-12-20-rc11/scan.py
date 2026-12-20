"""Test the next two mandatory loads after a balanced intermediate step."""

import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "2026-12-20-rc10"))
from arc import F, Solver, read, require, schedule, start, trial, write

# isort: split
from turn import State


def run(work, part):
    m = Solver()
    base = start(m, work / "deep.npz", 122)
    q, field, f = read(m, work / "baseA.npz")
    loads = [t for t in schedule(q, set(range(1, len(q)))) if t > base.load]
    require(f == F and loads[:2] == [q[55], (q[55] + q[56]) / 2], "mandatory goals")
    with np.load(work / "responses.npz") as z:
        ticks, p, du = z["ticks"], z["load"], z["du"]
    with np.load(work / "from-45.npz") as z:
        guide = z["u"][-1]
    other = field[56] - field[55]
    recent = None
    order = list(reversed(range(len(ticks))))[part::2]
    for i in order:
        t = int(ticks[i])
        v = base.hist[-1] + du[i]
        gap, _, stress, _, count, strain = m.evaluate(
            v - base.hist[-1], base.stress, p[i], F, False
        )
        require(gap < 1e-9 and base.load < p[i] < loads[0], "initial solution")
        node = State(
            base.rows + [[p[i], gap, count, strain, 0]], base.hist + [v], stress
        )
        init = guide if recent is None else recent
        passed = trial(m, node, q[55], init - v, 17)
        if passed is None:
            print("failed", t, m.iterations, flush=True)
            continue
        recent = passed.hist[-1]
        print("reached", t, passed.rows[-1][3], m.iterations, flush=True)
        for seed in [other / 2, passed.predictor(loads[1], 5), np.zeros_like(v)]:
            second = trial(m, passed, loads[1], seed, 16)
            if second is not None:
                break
        if second is None:
            continue
        print("next", t, second.rows[-1], flush=True)
        state = second
        for goal in loads[2:]:
            i = np.searchsorted(q, goal)
            raw = (field[i] - field[i - 1]) * (goal - state.load) / (q[i] - q[i - 1])
            for seed in [state.predictor(goal, 1), raw, state.predictor(goal, 5)]:
                result = trial(m, state, goal, seed, 23)
                if result is not None:
                    break
            if result is None:
                break
            state = result
            print("next", t, state.load, flush=True)
        write(m, state, work / f"route-{t}.npz")
        if state.load == 1.0:
            break
    print("finished", part, m.iterations)


if __name__ == "__main__":
    run(Path(sys.argv[1]), int(sys.argv[2]))
