"""Try the mandatory load and its successor from each equal-load state."""

import sys

from arc import F, Path, Solver, np, read, require, schedule, start, trial, write

# isort: split
from turn import State


def run(work):
    m = Solver()
    q, fields, f = read(m, work / "baseA.npz")
    base = start(m, work / "deep.npz", 122)
    with np.load(work / "roots.npz") as z:
        d, ticks, p = z["du"], z["ticks"], float(z["p"])
    goal = schedule(q, set(range(1, len(q))))
    goal = [x for x in goal if x > p]
    require(f == F and p > base.load and goal[0] == q[55], "wrong load")
    with np.load(work / "deep.npz") as z:
        guide = z["u"][-1]
    for t, delta in zip(ticks, d, strict=True):
        u = base.hist[-1] + delta
        gap, _, stress, _, count, strain = m.evaluate(
            u - base.hist[-1], base.stress, p, F, False
        )
        require(0 <= gap < 1e-9, "root")
        node = State(base.rows + [[p, gap, count, strain, 0]], base.hist + [u], stress)
        for g in goal:
            i = np.searchsorted(q, g)
            raw = (fields[i] - fields[i - 1]) * ((g - node.load) / (q[i] - q[i - 1]))
            local = node.predictor(g, 1)
            wide = node.predictor(g, 5)
            seeds = [raw, local, wide, 2 * local - wide]
            if g == goal[0]:
                seeds = [guide - u, local, wide, raw, local * 0.35, 2 * local - wide]
            for index, v in enumerate(seeds):
                result = trial(m, node, g, v, 25)
                if result is not None:
                    print(
                        "passed", t, g, index, result.rows[-1], m.iterations, flush=True
                    )
                    node = result
                    break
            else:
                break
        print("end", t, node.load, m.iterations, flush=True)
        if node.load >= goal[0]:
            write(m, node, work / f"from-{t}.npz")


if __name__ == "__main__":
    run(Path(sys.argv[1]))
