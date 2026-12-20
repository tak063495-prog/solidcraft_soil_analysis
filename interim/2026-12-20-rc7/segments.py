"""Refine selected intervals of a complete load path at fixed strength.

Every original load after the restart must be visited. Failed trials never
advance the history. For a requested split the load is computed using the
same floating-point average as the independent archive verifier.
"""

import argparse
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path[:0] = [
    str(HERE.parent / "2026-12-20-rc6"),
    str(HERE.parent / "2026-12-20-rc5"),
]
from load_predictor import Crossing, read, sample

# isort: split
from cross import require


def schedule(levels, split):
    require(
        len(levels) > 1
        and levels[0] == 0
        and levels[-1] == 1
        and (np.diff(levels) > 0).all()
        and set(split) <= set(range(1, len(levels))),
        "invalid levels",
    )
    out = []
    for j, goal in enumerate(levels[1:], 1):
        if j in split:
            half = (levels[j - 1] + goal) / 2
            require(levels[j - 1] < half < goal, "unrepresentable midpoint")
            out.append(half)
        out.append(goal)
    return out


def save(m, rows, hist, s, f, out):
    with out.open("xb") as fp:
        np.savez_compressed(
            fp,
            coords=m.coords,
            cells=m.cells,
            free=m.free,
            load=m.load,
            ids=m.ids,
            u=np.array(hist),
            stress=s,
            progress=np.array(rows),
            factor=f,
            diagonal="original",
            midpoints=False,
        )


def run(
    src,
    out,
    split,
    budget,
    bias=0.0,
    cut=2,
    limit=26,
    local=False,
    restart=None,
    keep=None,
):
    require(
        not out.exists()
        and split
        and budget > 0
        and 0 <= bias <= 1
        and 2 <= cut <= 5
        and limit > 0,
        "bad options",
    )
    m = Crossing(4, 2)
    m.iterations = 0
    q, h, f = read(m, src)
    require(1 <= f <= 1.35 and max(np.diff(q)) <= 1 / 16, "invalid source")
    goals = schedule(q, set(split))
    if restart is None:
        require(keep is None, "unexpected keep")
        keep = min(split) - 1
        restart = src
    else:
        levels, _, factor = read(m, restart)
        require(
            f == factor and keep and 0 < keep < len(levels),
            "different strength or keep",
        )
    rows, hist, u, s = m.prefix(restart, keep, f)
    done = {row[0] for row in rows}
    p = rows[-1][0] if rows else 0.0
    require(all(t in done or t > p for t in goals), "restart skipped a target")
    targets = [t for t in goals if t > p]
    while targets and m.iterations < budget:
        t = targets[0]
        prev = hist[-2] if len(hist) > 1 else np.zeros_like(u)
        begin = rows[-2][0] if len(hist) > 1 else 0.0
        base = sample(q, h, p)
        guide = sample(q, h, t) - base + bias * (base - u)
        slope = (u - prev) * ((t - p) / (p - begin)) if p else guide
        for i, seed in enumerate((slope, guide) if local else (guide, slope)):
            trial = m.newton(seed, s, t, f, [0.0], limit)
            if trial is not None:
                break
        if trial is None:
            print("cut", p, t, m.iterations, flush=True)
            if t - p < 2 / 1048576:
                break
            nxt = p + (t - p) / cut
            targets.insert(0, nxt if nxt - p >= 1 / 1048576 else (t + p) / 2)
            continue
        delta, _, j = trial
        y = u + delta
        gap, _, s, _, count, strain = m.evaluate(y - u, s, t, f, False)
        require(gap < 1e-9, "failed cumulative displacement check")
        u, p = y, targets.pop(0)
        rows.append([p, gap, count, strain, j])
        hist.append(u)
        print("accepted", len(rows), p, i, gap, m.iterations, flush=True)
    require(
        all(v > p or v in {row[0] for row in rows} for v in goals), "missing target"
    )
    save(m, rows, hist, s, f, out)
    if targets:
        raise SystemExit("incomplete path")


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("src", type=Path)
    cli.add_argument("out", type=Path)
    cli.add_argument("--split", type=int, nargs="+", required=True)
    cli.add_argument("--budget", type=int, default=1050)
    cli.add_argument("--bias", type=float, default=0.0)
    cli.add_argument("--cut", type=int, default=2)
    cli.add_argument("--limit", type=int, default=26)
    cli.add_argument("--local", action="store_true")
    cli.add_argument("--restart", type=Path)
    cli.add_argument("--keep", type=int)
    run(**vars(cli.parse_args()))
