"""Re-equilibrate one load with a refined material update and a fixed prefix."""

import sys
from pathlib import Path

import numpy as np
from drift import F, Solver, read, require

# isort: split
from substep import Partitioned, plane


def solve(work, key, index, depth):
    src = work / f"{key}.npz"
    m = Solver()
    q, h, f = read(m, src)
    require(f == F and 1 <= index < len(q), "invalid step")
    _, _, u, s = m.prefix(src, index - 1, F)
    require(np.array_equal(u, h[index - 1]), "invalid prefix")
    p = q[index]
    v = h[index] - u
    g = Partitioned(0.0, 1)
    g.iterations = 0
    require(
        np.array_equal(g.cells, m.cells) and np.array_equal(g.load, m.load), "model"
    )
    for k in range(1, depth + 1):
        archived = work / f"local-{key}-{index}-{2**k}.npz"
        if archived.exists():
            with np.load(archived) as z:
                v = z["u"] - u
                require(
                    int(z["n"]) == 2**k and int(z["index"]) == index,
                    "mismatched starting point",
                )
            g.parts = 2**k
            require(g.evaluate(v, s, p, F, False)[0] < 1e-9, "failed starting point")
            continue
        n = 2**k
        g.parts = n
        solved = None
        seeds = [v] if n == 2 else [v, h[index] - u]
        for seed in [*seeds, 0.9 * v, 1.1 * v]:
            try:
                result = g.newton(seed, s, p, F, [0.0], 25)
                if result is not None:
                    dv = result[0]
                    for _ in range(3):
                        gap, r, _, D, _, _ = g.evaluate((u + dv) - u, s, p, F, True)
                        if gap < 2e-12:
                            break
                        dv = dv + g.direction(D, r)
                    total = u + dv
                    gap, _, _stress, _, _plastic, _strain = g.evaluate(
                        total - u, s, p, F, False
                    )
                    if gap < 1e-9:
                        solved = total - u
                        break
            except plane.NoReturn:
                pass
            print("retry", index, n, g.iterations, flush=True)
        if solved is None:
            print("stalled", index, n, g.iterations, flush=True)
            return
        print(
            "solution",
            index,
            n,
            gap,
            float(m.load @ solved),
            float(np.linalg.norm(m.full(total - h[index]), axis=1).max() * 1000),
            g.iterations,
            flush=True,
        )
        v = solved
        with (work / f"local-{key}-{index}-{n}.npz").open("xb") as fp:
            np.savez_compressed(fp, u=total, n=n, index=index)


if __name__ == "__main__":
    solve(Path(sys.argv[1]), sys.argv[2], int(sys.argv[3]), int(sys.argv[4]))
