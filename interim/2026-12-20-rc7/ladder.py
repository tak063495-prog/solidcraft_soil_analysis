"""Bisect an additional late load interval only on a full verified parent.

Try the last interval first, then prefer the widest remaining interval.
When the next interval does not converge, restore the exact parent prefix.
This is local refinement, not a uniform reduction of the maximum step.
"""

import argparse
import json
from pathlib import Path

import numpy as np
from vary import F, Solver, State, plane, probe, read, require, write


def attempt(m, base, q, h, start, limit):
    j = start
    p = (q[j] + q[j - 1]) / 2
    delta = (h[j] - h[j - 1]) / 2
    state = base
    for k in range(j - 1, len(q)):
        if k < j:
            y = h[j - 1] + delta
            t = p
            preds = [delta]
        else:
            y = h[k]
            t = q[k]
            preds = [y - state.hist[-1], delta if k == j else y - h[k - 1]]
        for guess in preds:
            try:
                new = probe(m, state, t, guess, limit)
            except plane.NoReturn:
                new = None
            if new is not None:
                break
        if new is None:
            return None, state.load
        state = new
    return state, state.load


def candidates(q, first):
    require(
        2 <= first < len(q) and q[0] == 0 and q[-1] == 1 and np.all(np.diff(q) > 0),
        "bad levels",
    )
    return sorted(
        (i for i in range(first, len(q)) if q[i] - q[i - 1] >= 2 / 1048576),
        key=lambda i: (i == len(q) - 1, q[i] - q[i - 1], i),
        reverse=True,
    )


def run(src, out, first, limit, budget, depth):
    out.mkdir()
    m = Solver()
    q, h, f = read(m, src)
    require(f == F and q[-1] == 1 and np.diff(q).max() <= 1 / 16, "wrong strength")
    rows, hist, _, s = m.prefix(src, first - 1, F)
    prefix = State(rows, hist, s)
    events = []
    for step in range(1, depth + 1):
        parents = {first: prefix}
        for j in range(first, len(q) - 1):
            node = parents[j]
            gap, _, stress, _, count, strain = m.evaluate(
                h[j] - h[j - 1], node.stress, q[j], F, False
            )
            require(gap < 1e-9, "changed parent")
            parents[j + 1] = State(
                node.rows + [[q[j], gap, count, strain, 0]], node.hist + [h[j]], stress
            )
        for j in candidates(q, first):
            if m.iterations >= budget:
                break
            n, level = attempt(m, parents[j], q, h, j, limit)
            events.append([step, j, level, m.iterations])
            print("attempt", *events[-1], flush=True)
            if n is None:
                continue
            file = out / f"ref{step}.npz"
            write(m, n, file)
            q, h, _ = read(m, file)
            print("complete", step, j, len(q) - 1, m.iterations, flush=True)
            break
        else:
            break
        if m.iterations >= budget:
            break
    (out / "events.json").write_text(
        json.dumps(events, indent=2, allow_nan=False) + "\n", newline="\n"
    )


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("src", type=Path)
    cli.add_argument("out", type=Path)
    cli.add_argument("--first", type=int, default=64)
    cli.add_argument("--limit", type=int, default=17)
    cli.add_argument("--budget", type=int, default=1150)
    cli.add_argument("--depth", type=int, default=6)
    run(**vars(cli.parse_args()))
