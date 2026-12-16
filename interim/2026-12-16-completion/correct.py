"""Predict a corrected interface path. Only surface_audit.py can accept it."""

import hashlib
import json
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
R = HERE.parent / "2026-12-16-refinement"
sys.path.insert(0, str(R))

from checkpoint import coefficients
from contact import Seam, exact, grid_rule, material, partitions, require
from surface import integrate

RANGES = {
    "a": (830, 1049),
    "b": (2003, 3072),
    "c": (3073, 3613),
    "d": (3706, 4156),
    "bc": (2003, 3613),
}


def forces(
    folder,
    model,
    z,
    part,
    tol,
    workers,
    guard,
    rotation,
    depth,
    degree=24,
    interpolation=0.0,
    start=3,
    memory=0,
):
    lo, hi = RANGES[part]
    ix = model["ix"]
    cache = None
    if part == "c":
        cache = [coefficients(z[2001:3072, ids], degree) for ids in ix]
    return integrate(
        folder / "replay_surface.exe",
        z[lo - 2 : hi],
        ix,
        lo == 830,
        tol,
        workers=workers,
        rotation=rotation,
        guard=guard,
        depth=depth,
        cache=cache,
        interpolation=interpolation,
        start=start,
        memory=memory,
    )


def increment(old, new, tau):
    counts = partitions(old, new)
    return material(old, new, tau, counts)[0][:, :2], counts


def solve(model, lo, hi, old, f, level=3, skip=0):
    ix = model["ix"]
    seam = Seam(*grid_rule(level, ix), ix, 9)
    K = model["stiff"]
    scale = model["scale"]
    origin = model["offset"]
    shape = seam.shape
    z = old.copy()
    initial = 829 if lo == 830 else 3705 if lo == 3706 else 2002
    prev = shape @ old[initial - 1]
    traction = prev[:, :2] * 2e5 if lo == 830 else np.zeros((len(prev), 2))
    for j in range(initial, lo - 1):
        new = shape @ old[j]
        traction = increment(prev, new, traction)[0]
        prev = new
    seam.old = prev
    seam.tau = traction
    maxima = []
    for i in range(lo - 1, hi):
        target = shape @ old[i]
        tau, _counts = increment(prev, target, traction)
        prev, traction = target, tau
        x = z[i].copy()
        for it in range(10):
            cur = shape @ x
            t, n = increment(seam.old, cur, seam.tau)
            # Only changes in traction use a coarser predictor. The independent
            # acceptance pass replays the resulting path on the adaptive mesh.
            q = np.empty((25, 3))
            q[:, :2] = f[i - lo + 1] + seam.weighted @ (t - traction)
            q[:, 2], _ = exact(x[:, 2], ix, 10)
            residual = K @ (x.ravel() - origin[i]) + q.ravel()
            gap = np.sqrt(2) * np.linalg.norm(residual) / scale[i]
            if it == 0:
                before = gap
            if gap < 1.0e-12 or i < skip:
                break
            x -= np.linalg.solve(seam.jacobian(K, x, cur, n), residual).reshape(25, 3)
        else:
            raise ValueError((i, gap))
        maxima.append([before, gap, it, np.max(abs(x - old[i]))])
        seam.old, seam.tau = cur, t
        z[i] = x
        if (i + 1) % 256 == 0:
            print("balance", i + 1, flush=True)
    return z, np.array(maxima)


def digest(history):
    return hashlib.sha256(np.ascontiguousarray(history, dtype="<f8")).hexdigest()


def readmodel(root, side):
    with np.load(root / ("model" + side + ".npz"), allow_pickle=False) as data:
        return {k: data[k] for k in data.files}


if __name__ == "__main__":
    import argparse

    cli = argparse.ArgumentParser()
    cli.add_argument("folder", type=Path)
    cli.add_argument("side", choices=("plus", "minus"))
    cli.add_argument("part", choices=RANGES)
    cli.add_argument("output")
    cli.add_argument("--prefix", nargs="+", default=[])

    cli.add_argument("--tol", type=float, default=1e-10)
    cli.add_argument("--guard", type=int, default=10)
    cli.add_argument("--depth", type=int, default=14)
    cli.add_argument("--degree", type=int, default=24)
    cli.add_argument("--start", type=int, default=3)
    cli.add_argument("--workers", type=int, default=3)
    cli.add_argument("--rotation", type=int, default=0)
    cli.add_argument("--level", type=int, default=3)
    cli.add_argument("--interpolation", type=float, default=0.0)
    cli.add_argument("--skip", type=int, default=0)
    cli.add_argument("--memory", type=int, default=0)
    cli.add_argument("--check", action="store_true")
    opt = cli.parse_args()
    root = opt.folder
    dest = root / (opt.output + ".npz")
    require(not dest.exists(), "choose another name")
    model = readmodel(root, opt.side)
    old = model["z"].copy()
    for name in opt.prefix:
        with np.load(root / (name + ".npz")) as d:
            l, h = d["range"]
            require(str(d["side"]) == opt.side, "wrong side")
            old[l - 1 : h] = d["z"]
    lo, hi = RANGES[opt.part]
    first = 2002 if opt.part == "c" else lo - 1
    history_hash = digest(old[first - 1 : hi])
    f, e, meta = forces(
        root,
        model,
        old,
        opt.part,
        opt.tol,
        opt.workers,
        opt.guard,
        opt.rotation,
        opt.depth,
        opt.degree,
        opt.interpolation,
        opt.start,
        opt.memory,
    )
    print(
        "integration",
        lo,
        hi,
        np.max(np.linalg.norm(e, axis=(1, 2))) * np.sqrt(2) / model["scale"][-1],
        flush=True,
    )
    z, stats = solve(model, lo, hi, old, f, opt.level, hi if opt.check else opt.skip)
    print(
        "peak",
        stats.max(axis=0),
        np.argmax(stats[:, 0]) + lo,
        np.sum(stats[:, 0] >= 1e-10),
        flush=True,
    )
    np.savez(
        dest,
        z=z[lo - 1 : hi],
        base=old[lo - 1 : hi],
        f=f,
        e=e,
        meta=meta,
        stats=stats,
        side=opt.side,
        range=[lo, hi],
        history_hash=history_hash,
        options=json.dumps(vars(opt), default=str, sort_keys=True),
    )
