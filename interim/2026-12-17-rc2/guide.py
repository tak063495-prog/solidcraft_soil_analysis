"""Try fixed-strength steps with increments interpolated from a separate history."""

import argparse
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "2026-12-16-refinement"))
from advance import Continuation, require


def ramp(q, history, p):
    i = min(int(np.searchsorted(q, p, side="left")), len(q) - 1)
    if i == 0:
        return history[0] * (p / q[0])
    return history[i - 1] + (history[i] - history[i - 1]) * (
        (p - q[i - 1]) / (q[i] - q[i - 1])
    )


def solve(path, guide, out, keep, factor, steps, budget, scale):
    require(
        keep >= 2
        and not out.exists()
        and out.suffix == ".npz"
        and steps >= 16
        and factor > 0
        and scale > 0,
        "bad restart",
    )
    m = Continuation(4, 2)
    m.iterations = 0
    data, hist, u, s = m.prefix(path, keep, factor)
    p = data[-1][0]
    with np.load(guide, allow_pickle=False) as a:
        for key in ("coords", "cells", "ids", "load", "free"):
            np.testing.assert_array_equal(a[key], getattr(m, key))
        q, ref = a["progress"][:, 0], a["u"]
    require(np.diff(q, prepend=0.0).min() > 0 and len(q) == len(ref), "bad guide")
    while p < 1 and m.iterations < budget:
        # Avoid taking a vanishing step on the first poorly conditioned branch.
        # Test nearby targets and both local and external predictors.
        tangent = (u - hist[-2]) / (p - data[-2][0])
        start = ramp(q, ref, p * scale)
        seen = set()
        accepted = False
        for ratio in (1.0, 0.75, 0.5, 0.875, 0.625, 0.375, 0.25, 0.125, 0.0625):
            t = min(p + ratio / steps, 1.0)
            if t in seen:
                continue
            seen.add(t)
            dv = ramp(q, ref, t * scale) - start
            seeds = [
                ("guide", dv),
                ("secant", tangent * (t - p)),
                ("mean", 0.5 * (dv + tangent * (t - p))),
            ]
            for name, seed in seeds:
                if m.iterations >= budget:
                    break
                trial = m.newton(seed, s, t, factor, [0.0], 22)
                if trial is None:
                    print("retry", p, t, name, m.iterations, flush=True)
                    continue
                v = u + trial[0]
                err, _, st, _, count, dep = m.evaluate(v - u, s, t, factor, False)
                require(err < 1e-9, "bad committed residual")
                hist.append(v)
                data.append([t, err, count, dep, trial[2]])
                p, u, s = t, v, st
                print("ok", len(data), p, err, m.iterations, name, flush=True)
                accepted = True
                break
            if accepted:
                break
        if not accepted:
            break
    np.savez_compressed(
        out,
        coords=m.coords,
        cells=m.cells,
        ids=m.ids,
        free=m.free,
        load=m.load,
        u=hist,
        progress=data,
        stress=s,
        factor=factor,
        diagonal="original",
    )
    if p < 1:
        raise SystemExit(f"stopped at {p}")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for k in ("path", "guide", "out"):
        parser.add_argument(k, type=Path)
    parser.add_argument("keep", type=int)
    parser.add_argument("--steps", type=int, default=16)
    parser.add_argument("--factor", type=float, default=1.30)
    parser.add_argument("--scale", type=float, default=1.0)
    parser.add_argument("--budget", type=int, default=950)
    solve(**vars(parser.parse_args()))
