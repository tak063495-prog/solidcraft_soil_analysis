"""Compute a minimum-norm change to the gravity schedule for a given increase in the last load."""

import argparse
import hashlib
import json
from pathlib import Path
from types import SimpleNamespace

import numpy as np
from adjoint import require
from sweep import sample


def system(du, q, u, base, alpha):
    n = len(q)
    require(
        du.shape == (n, u.shape[1], n) and alpha > 0, "bad derivative shape or penalty"
    )
    k = np.zeros((n, n))
    for j, block in enumerate(du):
        scale = np.linalg.norm(u[j + 1] - u[j]) ** 2
        require(scale > 0, "zero step")
        k += block.T @ block / scale
    # Also penalize large relative changes to the individual load increments.
    diff = np.diff(np.eye(n), axis=0, prepend=np.zeros((1, n)))
    W = diff / np.diff(q, prepend=base)[:, None]
    return k + alpha * (W.T @ W)


def controls(k, g):
    # Minimize w^T K w with g^T w = 0 and w[-1] = 1.
    K = k[:-1, :-1]
    a, b = np.linalg.solve(K, np.column_stack((-k[:-1, -1], g[:-1]))).T
    den = g[:-1] @ b
    require(den > 0 and np.isfinite(den), "degenerate path")
    return np.r_[a - b * ((g[:-1] @ a + g[-1]) / den), 1.0]


def run(src, deriv, start, alpha, steps, out, budget):
    with np.load(src) as data, np.load(deriv) as d:
        keep = int(d["keep"])
        require(
            int(d["point"]) == 18716
            and str(d["sha256"]) == hashlib.sha256(src.read_bytes()).hexdigest(),
            "wrong source",
        )
        q = d["levels"]
        u = data["u"][keep - 1 :]
        g = d["grad"][-1]
        i = start - 1 - keep
        require(0 <= i < len(q) - 1, "invalid start")
        k = system(d["increment_du"], q, u, data["progress"][keep - 1, 0], alpha)
        w = controls(k[i:, i:], g[i:])
        weights = {str(start + j): float(v) for j, v in enumerate(w[:-1]) if v != 0}
        print(
            start,
            np.round(w, 4),
            round(float(np.sqrt(w @ k[i:, i:] @ w)), 5),
            flush=True,
        )
    opt = SimpleNamespace(
        src=src,
        derivative=deriv,
        seed="total",
        steps=steps,
        weights=weights,
        out=out,
        site=18716,
        budget=budget,
    )
    sample(opt)
    for j, h in enumerate(steps):
        file = out / f"trial-{j}.npz"
        if file.is_file():
            file.with_suffix(".json").write_text(
                json.dumps([keep, weights, h, "total"]) + "\n", encoding="utf8"
            )


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    for key in ("src", "deriv", "out"):
        p.add_argument(key, type=Path)
    p.add_argument("start", type=int)
    p.add_argument("steps", type=float, nargs="+")
    p.add_argument("--alpha", type=float, default=0.1)
    p.add_argument("--budget", type=int, default=250)
    run(**vars(p.parse_args()))
