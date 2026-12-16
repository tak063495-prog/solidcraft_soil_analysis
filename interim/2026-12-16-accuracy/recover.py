"""Retry a stalled gravity path from earlier equilibria, using the same model."""

import argparse
from pathlib import Path

import numpy as np
from quad import Continuation, Quad, require

FACTOR = 1.35


def candidates(levels, width):
    """Prefer the latest state. Never enlarge the original maximum increment."""
    require(
        len(levels) > 0 and levels[-1] < 1 and np.all(np.diff(levels, prepend=0) > 0),
        "bad load levels",
    )
    cap = min(width, np.diff(levels, prepend=0).max())
    return [k for k in range(len(levels), 1, -1) if 1 - levels[k - 1] <= cap]


def close(path, out, width):
    with np.load(path, allow_pickle=False) as a:
        require(
            "partitions" not in a
            and not a.get("midpoints")
            and a.get("factor", FACTOR) == FACTOR,
            "unsupported restart",
        )
        tag = str(a.get("diagonal", "original"))
        if tag.startswith("q8-"):
            model = Quad(*map(int, tag.split("-")[1:]))
        else:
            model = Continuation(4, 2, diagonal=tag)
        require(
            a["progress"].shape == (len(a["u"]), 5)
            and len(model.w) == len(a["stress"]),
            "wrong integration rule",
        )
        levels = a["progress"][:, 0]
        keep = candidates(levels, width)
    model.iterations = 0
    for k in keep:
        rows, hist, u, s = model.prefix(path, k, FACTOR)
        p = levels[k - 1]
        seed = (u - hist[-2]) * ((1 - p) / (p - levels[k - 2]))
        trial = model.newton(seed, s, 1.0, FACTOR, [0.0], 32)
        print(k, p, trial is not None, model.iterations, flush=True)
        if trial is None:
            continue
        dv, _, it = trial
        nxt = u + dv
        gap, _, stress, _, count, strain = model.evaluate(
            nxt - u, s, 1.0, FACTOR, False
        )
        require(gap < 1e-9, "unbalanced final update")
        with out.open("xb") as f:
            np.savez_compressed(
                f,
                coords=model.coords,
                cells=model.cells,
                free=model.free,
                load=model.load,
                u=np.array([*hist, nxt]),
                progress=np.array([*rows, [1.0, gap, count, strain, it]]),
                stress=stress,
                ids=model.ids,
                factor=FACTOR,
                diagonal=tag,
                midpoints=False,
                kept=k,
            )
        return k
    return None


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("prefix", type=Path)
    cli.add_argument("out", type=Path)
    cli.add_argument("--width", type=float, default=1 / 32)
    opt = cli.parse_args()
    require(not opt.out.exists() and 0 < opt.width <= 1, "bad restart controls")
    if not close(opt.prefix, opt.out, opt.width):
        raise SystemExit("no equilibrium found")
