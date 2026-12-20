"""Continue from a locally reintegrated endpoint, keeping other increments unchanged."""

import sys
from pathlib import Path

import numpy as np
from branch import schedule, start, trial
from drift import F, Solver, read, require, update
from turn import State


def run(work, part):
    m = Solver()
    m.iterations = 0
    q, h, _ = read(m, work / "baseA.npz")
    base = start(m, work / "deep.npz", 123)
    todo = [t for t in schedule(q, set(range(1, len(q)))) if t > q[55]]
    for n in [64, 32, 16, 8, 4, 2][part::2]:
        with np.load(work / f"local-deep-124-{n}.npz") as z:
            v = z["u"]
        strain = (m.B @ (v - base.hist[-1])).reshape(-1, 3)
        sig, _, count = update(base.stress, strain, F, n, tangent=False)
        gap = (
            np.linalg.norm(m.BT @ (m.w * sig[:, :3]).ravel() - q[55] * m.load) / m.norm
        )
        require(gap < 1e-9, "restart")
        state = State(
            base.rows + [[q[55], gap, count, np.linalg.norm(strain, axis=1).max(), 0]],
            base.hist + [v],
            sig,
        )
        goals = list(todo)
        cuts = 0
        while goals and m.iterations < 1400:
            p = goals[0]
            i = np.searchsorted(q, p)
            raw = (h[i] - h[i - 1]) * (p - state.load) / (q[i] - q[i - 1])
            for seed in [
                raw,
                state.predictor(p, 1),
                np.zeros_like(v),
                state.predictor(p, 6),
            ]:
                node = trial(m, state, p, seed, 26)
                if node is not None:
                    break
            if node is None:
                if p - state.load < 2**-17 or cuts == 7:
                    break
                cuts += 1
                goals.insert(0, (p + state.load) / 2)
                continue
            goals.pop(0)
            state = node
            print(
                "advanced", n, state.load, state.rows[-1][1], m.iterations, flush=True
            )
        print("stop", n, state.load, len(state.rows), m.iterations, flush=True)
        if len(state.rows) > 124:
            with (work / f"past-{n}.npz").open("xb") as f:
                np.savez_compressed(
                    f, u=np.asarray(state.hist[124:]), rows=state.rows[124:]
                )


if __name__ == "__main__":
    run(Path(sys.argv[1]), int(sys.argv[2]))
