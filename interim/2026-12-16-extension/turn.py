"""Explore nearby equilibria on either side of a local turning point."""

import argparse
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent.parent / "2026-12-16-continued"))
from frozen import predict
from original_tri6 import model
from search import F, State, probe, write


def tip(m, base, fields, q, options):
    u = base.hist[-1]
    v = fields[-1] - u
    for t in options:
        if t <= base.load:
            continue
        node = probe(m, base, t, v * ((t - base.load) / (q - base.load)), 24)
        if node is not None:
            return node


def check(m, base, fields, q, start, fine):
    node = tip(
        m,
        base,
        fields,
        q,
        [1.0, q + 0.00004, q, q - 0.00005]
        if not fine
        else [q + 0.000025, q, q - 0.00002, 1.0],
    )
    if node is None:
        return None
    loads = [node.load]
    h = 0.0003 if not fine else 0.000025
    best = node
    while h >= 0.000002 and best.load < 1.0 and m.iterations - start < 100:
        v = best.hist[-1] - base.hist[-1]
        d = predict(m, base, v, best.load)
        t = min(best.load + h, 1.0)
        new = probe(m, base, t, v + (t - best.load) * d)
        if new is None:
            h = (t - best.load) * 0.5
            continue
        best = new
        loads.append(t)
        h *= 1.6
    return best, loads


def attempt(m, a):
    m.iterations = 0
    with np.load(a.src) as f:
        fields = f["u"]
        levels = f["progress"][:, 0]
    rows, hist, u, s = m.prefix(a.src, a.keep, F)
    base = State(rows, hist, s)
    v = fields[a.keep] - u
    p = levels[a.keep]
    h = a.first
    peak = levels[-1]
    for k in range(60):
        if m.iterations >= a.budget:
            break
        if not base.load < p + h < levels[-1]:
            h *= 0.5
            if abs(h) < a.minimum:
                break
            continue
        d = predict(m, base, v, p)
        n = probe(m, base, p + h, v + d * h)
        print("step", k, p, h, n is not None, m.iterations, flush=True)
        if n is None:
            h *= 0.5
            if abs(h) < a.minimum:
                break
            continue
        v = n.hist[-1] - u
        p = n.load
        h *= 1.5
        if abs(h) < 0.000001 and k % 3 != 0:
            continue
        prior = n
        for j in range(a.keep + 1, len(fields) - 1):
            if levels[j] <= prior.load:
                continue
            inc = fields[j] - fields[j - 1]
            scale = (levels[j] - prior.load) / (levels[j] - levels[j - 1])
            w = probe(m, prior, levels[j], inc * scale)
            if w is None:
                w = probe(m, prior, levels[j], fields[j] - prior.hist[-1])
            if w is None:
                prior = None
                break
            prior = w
        if prior is not None:
            tail = check(m, prior, fields, levels[-1], m.iterations, a.fine)
            print("path", p, tail[0].load if tail else None, m.iterations, flush=True)
            if tail and tail[0].load > peak:
                peak = tail[0].load
                write(m, tail[0], a.out / f"best-{k}.npz")
                print("best", peak, tail[1], flush=True)
                if peak == 1.0:
                    return
    print("end", p, peak, flush=True)


if __name__ == "__main__":
    c = argparse.ArgumentParser()
    c.add_argument("src", type=Path)
    c.add_argument("out", type=Path)
    c.add_argument("keep", type=int)
    c.add_argument("--first", type=float, default=0.00012)
    c.add_argument("--minimum", type=float, default=1.0e-7)
    c.add_argument("--budget", type=int, default=540)
    c.add_argument("--fine", action="store_true", help="narrow the final trial range")
    args = c.parse_args()
    args.out.mkdir()
    attempt(model("2"), args)
