"""Choose a load schedule direction using one-sided terminal-load derivatives.

Each gradient predicts a change of the achievable final load at a fixed
trial yield margin. Rejected schedules contribute derivatives only. Never
reuse their stresses when restarting from the unchanged equilibrium prefix.
"""

import argparse
import json
import sys
from itertools import combinations
from pathlib import Path

import numpy as np
from guards import imminent, limits, restrict

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "2026-12-20-rc4"))
from advance_limit import Solver, adjust, gradients, load, plane, require, system, write

SITE = 18716
PENULTIMATE = 18615


def slope(g):
    require(np.all(np.isfinite(g)) and abs(g[-1]) > 1e-8, "invalid derivative")
    return -g[:-1] / g[-1]


def common_direction(metric, branches):
    """Minimize a quadratic cost with row-wise unit gain constraints."""
    a = np.stack(branches)
    require(a.ndim == 2 and len(a) <= 7 and np.isfinite(a).all(), "bad slopes")
    # Enumerating the active sets keeps this small prediction problem
    # independent of nonlinear optimization tolerances.
    y = np.linalg.solve(metric, a.T)
    gram = a @ y
    best, value = None, np.inf
    for n in range(1, min(a.shape) + 1):
        for group in combinations(range(len(a)), n):
            block = gram[np.ix_(group, group)]
            if np.linalg.cond(block) > 1e11:
                continue
            w = np.linalg.solve(block, np.ones(n))
            if min(w) < -1e-8:
                continue
            d = y[:, group] @ w
            if min(a @ d) >= 1 - 1e-7 and (loss := d @ metric @ d) < value:
                best, value = d, loss
    return best


def analyze(m, base, q, u, observe=None):
    du, table = gradients(m, base, q, u, SITE, incremental=True, observe=observe)
    return du, slope(table[-1][1])


def tail(state, keep):
    q = np.array([row[0] for row in state.rows])
    step = np.diff(q, prepend=0)
    require(0 < step.min() <= step.max() <= 1 / 16 and q[-1] <= 1, "invalid levels")
    return q[keep:], np.asarray(state.hist[keep:])


def solve(src, dest, keep, h, alpha, memory, budget, guards=0, joint=False):
    require(1 <= memory <= 6 and h > 0 and alpha > 0 and budget > 0, "bad controls")
    with np.load(src, allow_pickle=False) as z:
        require(
            float(z["factor"]) == 1.35
            and str(z["diagonal"]) == "original"
            and not bool(z["midpoints"])
            and 1 <= keep <= len(z["u"]) - 2,
            "wrong source",
        )
    m = Solver()
    m.iterations = 0
    require(int(joint) <= guards <= 4, "invalid constraint count")
    dest.mkdir()
    base, q, u = load(m, src, keep)
    anchor = base.stress.copy()
    branches = []
    trials = []
    best = None
    constraints = []

    def observe(i, t, dt):
        # Only the penultimate residual was stalling on this path.
        if i == len(q) - 2:
            constraints[:] = limits(t, dt[:, :, :-1], plane, 1.35)

    for turn in range(80):
        if m.iterations >= budget or q[-1] == 1:
            break
        du, current = analyze(m, base, q, u, observe if guards else None)
        held = {}
        if joint:
            held[0, PENULTIMATE] = constraints[0][1][PENULTIMATE]
        total = du.cumsum(axis=0)
        k = system(du, q, np.vstack((base.hist[-1], u)), base.load, alpha)
        jac = np.vstack((np.eye(len(q) - 1), current))
        metric = jac.T @ k @ jac
        moved = False
        delta = min(h, 1.0 - q[-1])
        for _ in range(16):
            if m.iterations >= budget or delta < 2e-10:
                break
            d = restrict(
                metric, [current, *branches], list(held.values()), common_direction
            )
            if d is None:
                if not branches:
                    break
                branches.pop()
                continue
            v = np.r_[d, current @ d]
            limit = min(delta, (1 - q[-1]) / v[-1])
            try:
                node, idx = adjust(
                    m,
                    base,
                    u,
                    q,
                    total,
                    v * limit,
                    SITE,
                    lock=PENULTIMATE if joint else None,
                )
            except plane.NoReturn:
                node, idx = None, -1
            np.testing.assert_array_equal(base.stress, anchor)
            end = float(node.load) if node else None
            print(
                "trial", turn, len(branches), limit, idx, end, m.iterations, flush=True
            )
            trials.append([turn, float(q[-1]), float(limit), idx, end, v.tolist()])
            if node is not None:
                newq, newu = tail(node, keep)
                if end > q[-1] + 1e-10 or end == 1:
                    branches = [current, *branches][:memory]
                    best = node
                    q, u = newq, newu
                    h = min(1e-4, max(2e-8, limit * 1.7))
                    moved = True
                    print("accepted", turn, end, h, flush=True)
                    break
                _, other = analyze(m, base, newq, newu)
                gain = other @ d
                if gain < 0.8:
                    branches = [other, *branches][:memory]
                    delta *= 0.8
                    continue
            if node is None and idx == len(q) - 2 and len(held) < guards:
                hit = imminent(constraints, d, held)
                if hit is not None and hit[0] < limit:
                    distance, mode, site, row = hit
                    held[mode, site] = row
                    print("guard", mode, site, distance, flush=True)
                    delta *= 0.85
                    continue
            delta *= 0.35
        if not moved:
            break
    if best is not None:
        write(m, best, dest / "improved.npz")
    (dest / "attempts.json").write_text(
        json.dumps(trials, allow_nan=False, indent=2) + "\n", newline="\n"
    )
    print("end", q[-1], flush=True)
    if q[-1] != 1:
        raise SystemExit("incomplete path")


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("src", type=Path)
    cli.add_argument("dest", type=Path)
    cli.add_argument("--keep", type=int, default=62)
    cli.add_argument("--h", type=float, default=4e-6)
    cli.add_argument("--alpha", type=float, default=0.1)
    cli.add_argument("--memory", type=int, default=4)
    cli.add_argument("--budget", type=int, default=500)
    cli.add_argument("--guards", type=int, default=0)
    cli.add_argument("--joint", action="store_true")
    solve(**vars(cli.parse_args()))
