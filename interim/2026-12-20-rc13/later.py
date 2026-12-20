"""Continue the verified single-midpoint restart with extra midpoints required."""

import sys
from pathlib import Path

from transfer import F, Solver, np, read, require, start, trial, write


def trace(work, first):
    m = Solver()
    q, h, f = read(m, work / "baseA.npz")
    require(57 <= first <= 68 and f == F, "wrong checkpoint")
    node = start(m, work / "past-mid.npz", first)
    expected = np.insert(q[1:first], 55, (q[55] + q[56]) / 2)
    np.testing.assert_array_equal(expected, [row[0] for row in node.rows])
    stop = False
    for j in range(first, 69):
        raw = (h[j] - h[j - 1]) / 2
        for target in ((q[j - 1] + q[j]) / 2, q[j]):
            for seed in (
                raw,
                node.predictor(target, 1),
                h[j] - node.hist[-1],
                node.predictor(target, 5),
                np.zeros_like(raw),
            ):
                result = trial(m, node, target, seed, 22)
                if result is not None:
                    break
            if result is None:
                stop = True
                break
            node = result
            print("reached", j, target, node.rows[-1][1], m.iterations, flush=True)
        if stop:
            break
    if len(node.rows) > first:
        write(m, node, work / f"tail-{first}.npz")
    print("end", first, node.load, len(node.rows), m.iterations, flush=True)


if __name__ == "__main__":
    trace(Path(sys.argv[1]), int(sys.argv[2]))
