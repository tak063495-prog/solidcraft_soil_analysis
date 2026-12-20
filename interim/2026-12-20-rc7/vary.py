"""Isolate one split at a time with no additional load cuts."""

import argparse
import json
import sys
from pathlib import Path

from segments import HERE, read, require

sys.path.insert(0, str(HERE.parent / "2026-12-20-rc6"))
from branches import Solver, plane, write
from search import F, State, probe


def run(src, dest, first, last, limit):
    m = Solver()
    levels, h, f = read(m, src)
    require(
        2 <= first <= last < len(levels) and f == F and levels[-1] == 1 and limit > 0,
        "invalid split",
    )
    dest.mkdir()
    rows, hist, _u, s = m.prefix(src, first - 1, f)
    log = []
    for j in range(first, last + 1):
        anchor = State(rows, hist, s)
        state = anchor
        p = (levels[j] + levels[j - 1]) / 2
        inc = (h[j] - h[j - 1]) / 2
        for k in range(j - 1, len(levels)):
            target = p if k < j else levels[k]
            old = h[k - 1] if k > j else h[j] - inc
            seed = inc if k < j else h[k] - state.hist[-1]
            trial = [seed]
            if k >= j:
                trial.append(h[k] - old)
            for i, predictor in enumerate(trial):
                try:
                    new = probe(m, state, target, predictor, limit)
                except plane.NoReturn:
                    new = None
                if new is not None:
                    break
            print("trial", j, k, target, i, new is not None, m.iterations, flush=True)
            if new is None:
                break
            state = new
        log.append([j, p, len(state.rows), float(state.load), m.iterations])
        print("result", *log[-1], flush=True)
        if state is not anchor:
            write(m, state, dest / f"at{j}.npz")
        if j < last:
            gap, _, s, _, count, strain = m.evaluate(
                h[j] - h[j - 1], s, levels[j], F, False
            )
            require(gap < 1e-9, "changed prefix")
            rows.append([levels[j], gap, count, strain, 0])
            hist.append(h[j])
    (dest / "runs.json").write_text(
        json.dumps(log, allow_nan=False, indent=2) + "\n", newline="\n"
    )


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("src", type=Path)
    cli.add_argument("dest", type=Path)
    cli.add_argument("--first", type=int, default=63)
    cli.add_argument("--last", type=int, default=68)
    cli.add_argument("--limit", type=int, default=19)
    run(**vars(cli.parse_args()))
