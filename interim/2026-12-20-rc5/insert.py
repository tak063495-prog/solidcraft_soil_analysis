"""Check whether a different equilibrium on the final-load response admits a full step."""

import argparse
import hashlib
import json
from pathlib import Path

import numpy as np
from trace_fold import Solver, load, pinned, plane, probe, require, write


def branch(src, comparison, dest, sign, budget):
    info = json.loads(comparison.read_bytes())
    require(
        info["source"] == hashlib.sha256(src.read_bytes()).hexdigest()
        and info["keep"] == 67
        and info["site"] == 18716,
        "wrong response",
    )
    dest.mkdir()
    m = Solver()
    m.iterations = 0
    state, q, fields = load(m, src, info["keep"])
    start = fields[-1] - state.hist[-1]
    prev = start
    p = q[-1]
    best = p
    rows = []
    accepted = None
    sequence = info["curves"][int(sign > 0)]
    targets = (
        [0.005, 0.04, 0.3, 0.65, 1.2, 1.7]
        if sign < 0
        else [0.05, 1.0, 4.0, 8.0, 16.0, 32.0, 50.0, 60.0, 70.0]
    )
    for i, (a, target, _) in enumerate(sequence):
        if not targets or m.iterations >= budget or best == 1:
            break
        try:
            item = pinned(m, state, p, prev, info["site"], margin=a, limit=25)
        except plane.NoReturn:
            break
        if item is None:
            break
        p = item.load
        prev = item.hist[-1] - state.hist[-1]
        if abs(p - target) > 1e-6:
            break
        if abs(a) < targets[0]:
            continue
        targets.pop(0)
        print("state", i, a, p, m.iterations, flush=True)
        # Approaches along the incoming secant, and towards the former end
        # point. Every trial uses the stress of the newly inserted step.
        candidates = [
            prev * (1.0 - p) / (p - state.load),
            start - prev + start * (1 - q[-1]) / (q[-1] - state.load),
        ]
        for j, seed in enumerate(candidates):
            try:
                node = probe(m, item, 1.0, seed, 19)
            except plane.NoReturn:
                node = None
            print("target", j, bool(node), m.iterations, flush=True)
            rows.append([i, a, p, j, node is not None])
            if node is not None:
                accepted = node
                best = 1.0
                break
        if best < 1 and p < q[-1] - 1e-6:
            try:
                node = pinned(
                    m, item, q[-1], start - prev, 18716, margin=1e-7, limit=14
                )
            except plane.NoReturn:
                node = None
            if node is not None and node.load > best:
                accepted = node
                best = node.load
            print("estimate", node.load if node else None, m.iterations, flush=True)
    if accepted is not None:
        require(
            all(
                0 < h <= 1 / 16
                for h in np.diff([v[0] for v in accepted.rows], prepend=0)
            )
            and best <= 1,
            "invalid path",
        )
        write(m, accepted, dest / "improved.npz")
    (dest / "attempts.json").write_text(
        json.dumps(
            {"sign": sign, "attempts": rows, "best": best}, allow_nan=False, indent=2
        )
        + "\n",
        newline="\n",
    )
    print("best", best)
    if best < 1:
        raise SystemExit("incomplete path")


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("src", type=Path)
    cli.add_argument("comparison", type=Path)
    cli.add_argument("dest", type=Path)
    cli.add_argument("sign", type=int, choices=(-1, 1))
    cli.add_argument("--budget", type=int, default=510)
    branch(**vars(cli.parse_args()))
