"""Use an auxiliary parameter only to predict an unregularized full-load root."""

import sys
from pathlib import Path

import numpy as np
from advance import Continuation, NoReturn, require


def follow(m, s, v, a, d, b, radius, weight):
    # Parameterize the trial curve by a hyperplane normal to the preceding
    # secant. Solve the bordered tangent by two RHS with the same factors.
    size = np.hypot(np.linalg.norm(d), weight * b)
    d = d / size
    b = b / size
    x = v + radius * d
    t = a + radius * b
    for i in range(16):
        if not 0 <= t < 0.4:
            return
        try:
            gap, res, D, _ = m.stage(x, s, 1.0, 1.35, t, True)
            if gap < 2e-9:
                return x, t, i
            if gap > 0.5:
                return
            el = m.stage(x, s, 1.0, 1.35, 1.0, False)[1]
            deriv = (el - res) / (1 - t)
            m.iterations += 1
            u, w = m.direction(D, np.column_stack([res, deriv])).T
        except NoReturn:
            return
        den = d @ w + weight**2 * b
        if abs(den) < 1e-14:
            return
        da = (radius - d @ (x + u - v) - weight**2 * b * (t - a)) / den
        x = x + u + w * da
        t += da
        if np.hypot(np.linalg.norm(x - v), weight * (t - a)) > 4 * radius:
            return


def solve(prefix, count, weight, out):
    require(not out.exists(), "choose a new history")
    m = Continuation(4, 2)
    rows, history, u, s = m.prefix(prefix, count, 1.35)
    m.iterations = 0
    alpha = 0.01
    first = m.iterate(
        np.zeros_like(u), s, 1.0, 1.35, [0.25, 0.0625, 0.015625, alpha], 40
    )
    if first is None:
        raise ValueError("no initial trial")
    v = first[0]
    d = np.zeros_like(v)
    b = -alpha
    radius = 0.002 * weight
    last_direct = 0
    for j in range(500):
        if radius < 1.0e-9 or m.iterations > 950:
            break
        if alpha < 0.002 and (j - last_direct > 14 or alpha * weight < radius):
            last_direct = j
            zero = m.newton(v, s, 1.0, 1.35, [0.0], 32)
            if zero is not None:
                nxt = u + zero[0]
                gap, _, stress, _, plastic, strain = m.evaluate(
                    nxt - u, s, 1.0, 1.35, False
                )
                require(gap < 1.0e-9, "unbalanced endpoint")
                np.savez_compressed(
                    out,
                    coords=m.coords,
                    cells=m.cells,
                    free=m.free,
                    load=m.load,
                    u=np.array([*history, nxt]),
                    stress=stress,
                    progress=np.array([*rows, [1.0, gap, plastic, strain, zero[2]]]),
                    ids=m.ids,
                    factor=1.35,
                )
                return
        trial = follow(m, s, v, alpha, d, b, radius, weight)
        if trial is None:
            radius *= 0.5
            continue
        x, t, i = trial
        d, b = x - v, t - alpha
        v, alpha = x, t
        print(j, t, i, radius, m.iterations, flush=True)
        radius = min(
            0.004 * weight, radius * (1.35 if i <= 5 else 0.85 if i > 9 else 1.0)
        )
    raise SystemExit("no unregularized endpoint")


if __name__ == "__main__":
    solve(Path(sys.argv[1]), int(sys.argv[2]), float(sys.argv[3]), Path(sys.argv[4]))
