"""Recompute a modified load path. Temporary equilibria only provide predictors."""

import argparse
import json
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
PREVIOUS = HERE.parent / "2026-12-16-continued"
sys.path.insert(0, str(PREVIOUS))
from frozen import predict
from original_tri6 import model, require
from search import initial, probe, write
from verify_tri6 import check, save


def follow(m, base, v, p, goals, reverse=False):
    for target in goals:
        require(
            base.load < target <= 1.0 and (target < p if reverse else p < target),
            "invalid trial sequence",
        )
        slope = predict(m, base, v, p)
        node = probe(m, base, target, v + (target - p) * slope)
        require(node is not None, "failed trial")
        p = target
        v = node.hist[-1] - base.hist[-1]
    return node


def revise(m, src, keep, shifts, tail):
    with np.load(src, allow_pickle=False) as data:
        u = data["u"]
        q = data["progress"][:, 0]
    require(60 <= keep < len(u) - 1 and shifts and tail, "invalid correction")
    base = initial(m, src, [keep])[keep]
    state = follow(
        m, base, u[keep] - base.hist[-1], q[keep], shifts, reverse=shifts[0] < q[keep]
    )
    for i in range(keep + 1, len(u) - 1):
        if q[i] <= state.load:
            continue
        v = (u[i] - u[i - 1]) * ((q[i] - state.load) / (q[i] - q[i - 1]))
        new = probe(m, state, q[i], v)
        if new is None:
            new = probe(m, state, q[i], u[i] - state.hist[-1])
        require(new is not None, "failed intermediate load")
        state = new
    require(q[-1] > state.load and state.load < tail[0] <= 1.0, "invalid endpoint")
    v = (u[-1] - state.hist[-1]) * ((tail[0] - state.load) / (q[-1] - state.load))
    tip = probe(m, state, tail[0], v)
    require(tip is not None, "failed endpoint")
    if len(tail) > 1:
        tip = follow(m, state, tip.hist[-1] - state.hist[-1], tip.load, tail[1:])
    return tip


def run(src, exe, out, recipe):
    reference = src
    m = model("2")
    m.iterations = 0
    meta = json.loads((PREVIOUS / "slope.json").read_bytes())
    plan = json.loads(recipe.read_bytes())
    with np.load(src, allow_pickle=False) as f:
        require(
            plan
            and [node[0] for node in meta["history"]] == f["progress"][:, 0].tolist(),
            "different initial history",
        )
    out.mkdir()
    for i, step in enumerate(plan, 1):
        node = revise(m, src, **step)
        src = out / ("original.npz" if i == len(plan) else f"intermediate-{i}.npz")
        write(m, node, src)
        print("accepted", i, len(node.hist), node.load, flush=True)
    info = check(src, exe, reference, prefix=60)
    require(
        info["mesh"] == meta["mesh"]
        and info["rust"]["progress"] == plan[-1]["tail"][-1],
        "wrong endpoint or mesh",
    )
    save(src, out / "slope", info)


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    for k in ("src", "exe", "out"):
        p.add_argument(k, type=Path)
    p.add_argument("--recipe", type=Path, default=HERE / "recipe.json")
    args = p.parse_args()
    run(**vars(args))
