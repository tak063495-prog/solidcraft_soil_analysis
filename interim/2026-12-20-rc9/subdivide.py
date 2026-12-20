"""Try subdivisions before the difficult turn and retain complete balanced states."""

import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "2026-12-20-rc8"))
from turn import F, Solver, read, require, schedule, start, trial, write


def solve(w):
    m = Solver()
    q, _h, f = read(m, w / "baseA.npz")
    require(f == F and q[-1] == 1.0, "source")
    base = start(m, w / "halfRedo.npz", 122)
    require(base.load == (q[54] + q[55]) / 2, "prefix")
    goals = [t for t in schedule(q, set(range(1, len(q)))) if t > base.load]
    best = q[55]
    for index, ratio in enumerate(
        [
            0.49,
            0.46,
            0.43,
            0.41,
            0.37,
            0.34,
            0.29,
            0.25,
            0.2,
            0.15,
            0.1,
            0.06,
            0.02,
            0.51,
            0.55,
            0.61,
            0.7,
            0.8,
        ]
    ):
        node = base
        todo = [base.load + ratio * (goals[0] - base.load), *goals]
        cuts = 0
        while todo:
            t = todo[0]
            local = node.predictor(t, 1)
            broad = node.predictor(t, 5)
            for seed in [local, broad, local * 0.35, 2 * local - broad]:
                nxt = trial(m, node, t, seed, 36)
                if nxt is not None:
                    node = nxt
                    todo.pop(0)
                    print(
                        "ok",
                        index,
                        ratio,
                        len(node.rows),
                        node.load,
                        m.iterations,
                        flush=True,
                    )
                    break
            else:
                if node.load >= q[55] and cuts < 3:
                    todo.insert(0, (node.load + t) / 2)
                    cuts += 1
                    continue
                break
        print("end", index, ratio, node.load, m.iterations, flush=True)
        if node.load > best:
            write(m, node, w / f"branch{index}.npz")
            best = node.load
        if best == 1.0 or m.iterations > 3800:
            break


if __name__ == "__main__":
    solve(Path(sys.argv[1]))
