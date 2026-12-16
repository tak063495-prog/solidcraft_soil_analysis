"""Try the remaining load in one increment with vanishing elastic regularization."""

import sys
from pathlib import Path

import numpy as np
from advance import Continuation, require


def solve(path, count, out):
    require(not out.exists(), "choose a new path")
    m = Continuation(4, 2)
    f = 1.35
    rows, history, u, s = m.prefix(path, count, f)
    m.iterations = 0
    # Leave the entire accepted material state unchanged while moving the
    # predictor from a linear elastic trial to the original stress update.
    alpha = 1.0
    v = m.iterate(np.zeros_like(u), s, 1.0, f, [alpha], 10)[0]
    h = 0.75
    slope = np.zeros_like(v)
    while h > 1.0e-8 and m.iterations < 650:
        target = max(0.0, alpha - h)
        guess = v + slope * (target - alpha)
        attempt = m.iterate(guess, s, 1.0, f, [target], 38)
        if attempt is None:
            print("cut", alpha, target, m.iterations, flush=True)
            h = (alpha - target) * 0.5
            continue
        z, j = attempt
        print("trial", target, np.max(abs(z)), m.iterations, flush=True)
        if target == 0:
            nxt = u + z
            gap, _, stress, _, plastic, strain = m.evaluate(nxt - u, s, 1.0, f, False)
            require(gap < 1.0e-9, "unbalanced endpoint")
            np.savez_compressed(
                out,
                coords=m.coords,
                cells=m.cells,
                free=m.free,
                load=m.load,
                u=np.array([*history, nxt]),
                stress=stress,
                progress=np.array([*rows, [1.0, gap, plastic, strain, j]]),
                ids=m.ids,
                factor=f,
            )
            return
        slope = (z - v) / (target - alpha)
        v = z
        h = max(1.0e-7, min(target * 0.75, h * 1.75))
        if target < 0.03 and m.iterations < 500:
            direct = m.newton(v, s, 1.0, f, [0.0], 29)
            if direct is not None:
                v = direct[0]
                slope = np.zeros_like(v)
                h = target
        alpha = target
    raise SystemExit("elastic predictor could not reach zero regularization")


if __name__ == "__main__":
    solve(Path(sys.argv[1]), int(sys.argv[2]), Path(sys.argv[3]))
