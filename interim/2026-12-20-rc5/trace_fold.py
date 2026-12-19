"""Continue the last fixed-stress increment using a trial yield margin as control.

Only replace the last load by a single verified equilibrium. Points sampled
along the response curve are independent trials from the same prefix.
"""

import argparse
import hashlib
import json
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "2026-12-20-rc4"))
from advance_limit import Solver
from sensitivity import F, load, plane, require, write, yield_margin
from sweep import pinned, probe

__all__ = ["Solver", "curve", "load", "pinned", "plane", "probe", "require", "write"]


def curve(src, dest, keep=67, site=18716, budget=450):
    m = Solver()
    m.iterations = 0
    with np.load(src, allow_pickle=False) as data:
        require(
            float(data["factor"]) == F
            and str(data["diagonal"]) == "original"
            and not bool(data["midpoints"]),
            "wrong source",
        )
    state, q, u = load(m, src, keep)
    require(
        0 <= site < len(m.w)
        and 0 < 1 - state.load <= 1 / 16
        and q[-1] < 1
        and budget > 0,
        "not a last load",
    )
    ref = state.stress.copy()
    B = m.B[site * 3 : site * 3 + 3]

    def value(v):
        return float(yield_margin((ref[site] + plane.CE @ (B @ v))[None])[0])

    start = u[-1] - state.hist[-1]
    report = {
        "source": hashlib.sha256(src.read_bytes()).hexdigest(),
        "keep": keep,
        "site": site,
        "start": float(state.load),
        "curves": [],
    }
    best = float(q[-1])
    winner = None
    dest.mkdir()
    for direction in (-1, 1):
        seq = []
        report["curves"].append(seq)
        step = 1e-3
        dv = start
        p = q[-1]
        margin = value(start)
        limit = m.iterations + budget // 2
        last = None
        for n in range(100):
            if m.iterations >= limit or step < 2e-6:
                break
            goal = direction * step if n == 0 else margin + direction * step
            multiplier = (goal - margin) / (margin - last[0]) if last else 0.0
            guess = dv + (dv - last[1]) * multiplier if last else dv
            z = p + (p - last[2]) * multiplier if last else p
            try:
                node = pinned(m, state, z, guess, site, margin=goal, limit=14)
            except plane.NoReturn:
                node = None
            np.testing.assert_array_equal(state.stress, ref)
            if node is None:
                step *= 0.4
                print("cut", direction, goal, step, m.iterations, flush=True)
                continue
            v = node.hist[-1] - state.hist[-1]
            a = value(v)
            force = m.evaluate(v, ref, node.load, F, False)[0]
            require(
                state.load < node.load <= 1
                and force < 1e-9
                and (node.load == 1 or abs(a - goal) < 1e-6),
                "different replay",
            )
            seq.append([a, float(node.load), float(force)])
            print("trial", direction, a, node.load, force, m.iterations, flush=True)
            if node.load > best:
                best = float(node.load)
                winner = node
            if node.load == 1:
                break
            last = margin, dv, p
            dv, p, margin = v, node.load, a
            step = min(20.0, step * 1.9)
        if best == 1:
            break
    if winner is not None:
        write(m, winner, dest / "improved.npz")
    report["best"] = best
    (dest / "comparison.json").write_text(
        json.dumps(report, indent=2, allow_nan=False) + "\n", newline="\n"
    )
    print("best", best)
    if best < 1:
        raise SystemExit("incomplete path")


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("src", type=Path)
    cli.add_argument("dest", type=Path)
    cli.add_argument("--keep", type=int, default=67)
    cli.add_argument("--budget", type=int, default=450)
    cli.add_argument("--site", type=int, default=18716)
    curve(**vars(cli.parse_args()))
