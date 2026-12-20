"""Resolve F=1.35 from zero using only approximate integer displacement predictors.

The predictor contains no stresses, residuals or converged double-precision
solutions. Material history is reconstructed by nonlinear solves in order.
"""

import argparse
from pathlib import Path

import numpy as np
from branches import Solver, plane, require, write
from search import F, State, probe


def encode(u):
    dv = np.diff(u, axis=0, prepend=np.zeros_like(u[:1]))
    scale = np.max(abs(dv), axis=1) / 32767
    require(np.isfinite(scale).all() and min(scale) > 0, "empty predictor")
    return np.rint(dv / scale[:, None]).astype("<i2"), scale


def prepare(source, dest):
    with np.load(source, allow_pickle=False) as data:
        require(
            float(data["factor"]) == F and str(data["diagonal"]) == "original",
            "wrong case",
        )
        pred, scale = encode(data["u"])
        with dest.open("xb") as fp:
            np.savez_compressed(
                fp, levels=data["progress"][:, 0], pred=pred, scale=scale
            )


def solve(src, dest):
    m = Solver()
    zero = np.zeros_like(m.load)
    current = State([[0.0]], [zero], np.zeros((len(m.w), 4)))
    with np.load(src, allow_pickle=False) as data:
        q, v, scale = data["levels"], data["pred"], data["scale"]
    require(
        v.shape == (68, len(zero))
        and v.dtype == "<i2"
        and q.shape == scale.shape == (68,)
        and np.isfinite(scale).all()
        and min(scale) > 0
        and q[-1] == 1
        and np.all((dx := np.diff(q, prepend=0)) > 0)
        and max(dx) <= 1 / 16,
        "bad seeds",
    )
    for step, (goal, vector, factor) in enumerate(zip(q, v, scale, strict=True), 1):
        delta = vector * factor
        try:
            node = probe(m, current, goal, delta, limit=16)
        except plane.NoReturn:
            node = None
        require(node is not None, f"predictor failed at step {step}")
        current = node
        print(step, goal, current.rows[-1][1], m.iterations, flush=True)
    write(m, State(current.rows[1:], current.hist[1:], current.stress), dest)


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("src", type=Path)
    cli.add_argument("dest", type=Path)
    cli.add_argument("--prepare", action="store_true")
    args = cli.parse_args()
    (prepare if args.prepare else solve)(args.src, args.dest)
