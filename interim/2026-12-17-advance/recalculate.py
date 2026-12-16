"""Rebuild the slope path from the verified previous checkpoint and trial increments."""

import argparse
import hashlib
import json
from pathlib import Path
from tempfile import TemporaryDirectory
from types import SimpleNamespace

import numpy as np
from sensitivity import HERE, Probe, load, require, run, write
from sweep import adjust, direction
from verify_tri6 import check, save

PREV = HERE.parent / "2026-12-16-extension"


def schedule(source, steps, previous_dir=PREV):
    prior = json.loads((previous_dir / "slope.json").read_bytes())
    ref = np.asarray(prior["history"])[:, 0]
    require(
        hashlib.sha256(source.read_bytes()).hexdigest() == prior["sha256"],
        "unverified source",
    )
    with np.load(source, allow_pickle=False) as f:
        np.testing.assert_array_equal(f["progress"][:, 0], ref)
    first, controls = controls_for(ref, steps)
    return first, controls, prior


def controls_for(ref, steps):
    ref = np.array(ref, dtype=float, copy=True)
    first = len(ref)
    for k, weights, h, seed in steps:
        require(seed in ("increment", "total"), "invalid seed")
        require(
            type(k) is int
            and isinstance(weights, dict)
            and weights
            and all(
                isinstance(j, str)
                and j.isdecimal()
                and str(int(j)) == j
                and np.isfinite(v)
                and v != 0
                for j, v in weights.items()
            ),
            "invalid weights",
        )
        idx = [int(j) - 1 for j in weights]
        require(
            1 <= k <= min(idx) <= max(idx) < len(ref) - 1 and h != 0 and np.isfinite(h),
            "invalid correction",
        )
        first = min(first, *idx)
        for j, val in weights.items():
            ref[int(j) - 1] += h * val
        span = np.diff(ref[:-1], prepend=0)
        require(
            np.isfinite(span).all()
            and min(span) > 0
            and max(span) <= 1 / 16
            and ref[-2] < 1,
            "invalid load controls",
        )
    require(first < len(ref) - 1, "empty path")
    return first, ref[:-1]


def recompute(source, recipe, exe, folder, *, previous_dir=PREV):
    steps = json.loads(recipe.read_bytes())
    prefix, loads, previous = schedule(source, steps, previous_dir)
    folder.mkdir()
    src = source
    m = Probe()
    m.iterations = 0
    with TemporaryDirectory() as tmp:
        for i, (keep, weights, h, seed) in enumerate(steps):
            path = Path(tmp) / f"predictor{i}.npz"
            run(SimpleNamespace(src=src, keep=keep, point=18716, out=path))
            with np.load(path) as d:
                du = d[seed + "_du"]
                g = d["grad"][-1]
            w = direction(g, weights, keep)
            first = min(int(j) - 1 - keep for j in weights)
            base, q, u = load(m, src, keep + first)
            end, _ = adjust(m, base, u, q, du[first:, :, first:], w[first:] * h, 18716)
            require(end is not None and end.load > q[-1], "failed continuation")
            src = (
                folder / "original.npz"
                if i == len(steps) - 1
                else Path(tmp) / f"stage{i}.npz"
            )
            write(m, end, src)
            print("accepted", i, end.load, m.iterations, flush=True)
    result = check(src, exe, source, prefix=prefix)
    require(result["mesh"] == previous["mesh"], "wrong mesh")
    np.testing.assert_array_equal(np.asarray(result["history"])[:-1, 0], loads)
    save(src, folder / "slope", result)


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    for arg in ("source", "exe", "folder"):
        p.add_argument(arg, type=Path)
    p.add_argument("--previous-dir", type=Path, default=PREV)
    p.add_argument("--recipe", type=Path, default=HERE / "recipe.json")
    recompute(**vars(p.parse_args()))
