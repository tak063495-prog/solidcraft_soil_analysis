"""Explore the effect of earlier gravity levels, refitting every subsequent equilibrium."""

import argparse
import json
from pathlib import Path

import numpy as np
from frozen import predict
from original_tri6 import model, require
from search import initial, probe, write


def correct(m, base, fields, levels, change, first):
    path = base
    for i in range(first, len(levels) - 1):
        q = levels[i] + change[i]
        if q <= path.load or q >= 1.0:
            return
        guess = fields[i] - path.hist[-1]
        if not np.array_equal(path.hist[-1], fields[i - 1]) or change[i] != 0.0:
            factor = (q - path.load) / (levels[i] - levels[i - 1])
            guess = (fields[i] - fields[i - 1]) * factor
        path = probe(m, path, q, guess)
        if path is None:
            print("fail", i + 1, q, m.iterations, flush=True)
            return
    return path


def climb(m, base, fields, q, best):
    if q <= base.load:
        # A perturbed level can overtake the old tip. It cannot seed this secant.
        return None
    u = base.hist[-1]
    z = fields[-1] - u
    options = [best + 0.000012, best, q, q - 0.00008]
    for t in dict.fromkeys(options):
        if t <= base.load:
            continue
        t = min(t, 1.0)
        tip = probe(m, base, t, z * ((t - base.load) / (q - base.load)))
        if tip is not None:
            break
    if tip is None:
        return
    loads = [tip.load]
    step = 0.00015
    for _ in range(14):
        if tip.load == 1.0:
            break
        t = min(tip.load + step, 1.0)
        v = tip.hist[-1] - u
        d = predict(m, base, v, tip.load)
        new = probe(m, base, t, v + (t - tip.load) * d)
        if new is None:
            step = (t - tip.load) * 0.5
            if step < 0.000005:
                break
            continue
        tip = new
        loads.append(t)
        step *= 1.6
    return tip, loads


def explore(m, a):
    with np.load(a.path) as src:
        fields = src["u"]
        levels = src["progress"][:, 0]
    require(
        len(fields) == len(levels)
        and np.all(np.diff(levels, prepend=0) > 0)
        and levels[-1] < 1.0
        and all(2 <= i < len(levels) for i in a.moves)
        and np.all(np.isfinite(a.deltas))
        and a.budget > 0,
        "invalid path or perturbation",
    )
    m.iterations = 0
    first = min(a.moves) - 1
    base = initial(m, a.path, [first])[first]
    best = levels[-1]
    for delta in a.deltas:
        for move in a.moves:
            if m.iterations >= a.budget or best == 1.0:
                return best
            change = np.zeros_like(levels)
            change[move - 1 : -1 if a.translate else move] = delta * 0.000001
            path = correct(m, base, fields, levels, change, first)
            if path is None:
                continue
            result = climb(m, path, fields, levels[-1], best)
            print(
                "try",
                move,
                delta,
                result[0].load if result else None,
                m.iterations,
                flush=True,
            )
            if result and result[0].load > best:
                node, loads = result
                best = node.load
                name = a.out / f"best-{m.iterations}"
                write(m, node, name.with_suffix(".npz"))
                name.with_suffix(".json").write_text(
                    json.dumps(
                        {
                            "loads": loads,
                            "move": move,
                            "delta": delta,
                            "translate": a.translate,
                        }
                    ),
                    encoding="utf8",
                )
                print("best", best, flush=True)
    return best


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("path", type=Path)
    p.add_argument("out", type=Path)
    p.add_argument("moves", nargs="+", type=int)
    p.add_argument("--translate", action="store_true")
    p.add_argument(
        "--deltas",
        nargs="+",
        type=float,
        default=[50, -50, 130, -130, 230, -230, 340, -340],
    )
    p.add_argument("--budget", type=int, default=780)
    a = p.parse_args()
    a.out.mkdir()
    if explore(model("2"), a) != 1.0:
        raise SystemExit("partial")
