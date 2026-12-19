"""Recompute the end-load sensitivity after each admissible change of the path.

The auxiliary yield equation supplies a predictor only. The accepted
paths are always replayed with the original return map and constant F.
"""

import argparse
import json
import sys
from pathlib import Path

import numpy as np
from scipy import sparse
from scipy.sparse.linalg import splu

HERE = Path(__file__).resolve().parent
sys.path[:0] = [
    str(HERE.parent / "2026-12-17-continuation"),
    str(HERE.parent / "2026-12-17-advance"),
]
from sensitivity import Probe, gradients, load, plane, require, write
from steer import controls, system
from sweep import adjust


class Solver(Probe):
    def stiffness(self, D):
        n = len(D)
        blocks = sparse.bsr_matrix(
            (D * self.w[:, :, None], np.arange(n), np.arange(n + 1)),
            shape=(3 * n, 3 * n),
        )
        return splu(
            (self.BT @ (blocks @ self.B)).tocsc(),
            permc_spec="MMD_AT_PLUS_A",
            diag_pivot_thresh=0.05,
            options={"SymmetricMode": True},
        )


def bundle_direction(k, rows):
    """Minimum energy change keeping all recent distinct margins stationary."""
    a = np.stack(rows)
    size = np.linalg.norm(a, axis=1)
    require(len(k) == a.shape[1] and min(size) > 0, "wrong sensitivity shape")
    # Near a switch the one-sided sensitivities can point in opposite
    # directions. Avoid alternating between them on successive iterations.
    axes = []
    for v in a / size[:, None]:
        if axes:
            mat = np.stack(axes)
            if (
                np.linalg.norm(v - np.linalg.lstsq(mat.T, v, rcond=None)[0] @ mat)
                < 0.05
            ):
                continue
        axes.append(v)
        if len(axes) >= len(k) - 1:
            break
    A = np.stack(axes)
    H = k[:-1, :-1]
    free = -np.linalg.solve(H, k[:-1, -1])
    Y = np.linalg.solve(H, A[:, :-1].T)
    gram = A[:, :-1] @ Y
    if np.linalg.cond(gram) > 1e10:
        return controls(k, a[0])
    w = free - Y @ np.linalg.solve(gram, A[:, -1] + A[:, :-1] @ free)
    return np.r_[w, 1.0]


def predict(du, levels, u, prior, g, alpha, start, recent):
    k = system(du, levels, u, prior, alpha)
    w = bundle_direction(k[start:, start:], [g[start:], *(v[start:] for v in recent)])
    v = np.r_[np.zeros(start), w]
    require(
        abs(g @ v) < 1e-7 * np.linalg.norm(g) * np.linalg.norm(v), "wrong predictor"
    )
    return v


def iterate(source, dest, keep, budget, h, alpha, memory=0):
    require(
        0 <= memory <= 4
        and budget > 0
        and np.isfinite(h)
        and h > 0
        and np.isfinite(alpha)
        and alpha > 0,
        "bad prediction controls",
    )
    with np.load(source, allow_pickle=False) as archive:
        require(
            float(archive["factor"]) == 1.35
            and str(archive["diagonal"]) == "original"
            and not bool(archive["midpoints"])
            and 0 < keep <= len(archive["u"]) - 2,
            "expected a fixed F=1.35 path with at least two adjustable loads",
        )
    m = Solver()
    dest.mkdir()
    history = []
    recent = []
    base, levels, u = load(m, source, keep)
    for step in range(100):
        if m.iterations >= budget or levels[-1] == 1:
            break
        old = levels[-1]
        du, values = gradients(m, base, levels, u, 18716, incremental=True)
        g = values[-1][1]
        accepted = False
        total = du.cumsum(axis=0)
        for start in sorted({0, max(0, len(levels) - 6), max(0, len(levels) - 3)}):
            newbase = base
            if start:
                newbase = load(m, source, keep + start)[0]
            v = predict(
                du,
                levels,
                np.vstack((base.hist[-1], u)),
                base.load,
                g,
                alpha,
                start,
                recent,
            )
            print("control", start, v, flush=True)
            for k in range(10):
                if m.iterations >= budget:
                    break
                delta = min(1.0 - old, h) * 2 ** (-k)
                try:
                    node, idx = adjust(
                        m,
                        newbase,
                        u[start:],
                        levels[start:],
                        total[start:, :, start:],
                        v[start:] * delta,
                        18716,
                    )
                except plane.NoReturn:
                    node, idx = None, -1
                print(
                    "try",
                    step,
                    start,
                    k,
                    delta,
                    idx,
                    node.load if node else None,
                    m.iterations,
                    flush=True,
                )
                if node is None or node.load <= old + 1.0e-10:
                    continue
                q = np.array([row[0] for row in node.rows])
                require(
                    np.all(np.diff(q, prepend=0) > 0)
                    and np.diff(q, prepend=0).max() <= 1 / 16
                    and q[-1] <= 1,
                    "inadmissible schedule",
                )
                source = dest / f"step-{step}.npz"
                write(m, node, source)
                levels = q[keep:]
                u = np.array(node.hist[keep:])
                history.append([step, old, float(node.load), delta, v.tolist()])
                (dest / "steps.json").write_text(json.dumps(history, indent=2) + "\n")
                recent = ([g] + recent)[:memory]
                h = min(0.001, delta * 2)
                accepted = True
                break
            if accepted:
                break
        if not accepted:
            break
    print("end", levels[-1], flush=True)
    if levels[-1] < 1:
        raise SystemExit("incomplete path")


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("source", type=Path)
    cli.add_argument("dest", type=Path)
    cli.add_argument("--keep", type=int, default=57)
    cli.add_argument("--budget", type=int, default=460)
    cli.add_argument("--h", type=float, default=2e-5)
    cli.add_argument("--memory", type=int, choices=range(5), default=0)
    cli.add_argument("--alpha", type=float, default=0.1)
    iterate(**vars(cli.parse_args()))
