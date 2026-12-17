"""Recheck C-02 displacements against the rebalanced adaptive surface trajectory."""

import argparse
import gzip
import hashlib
import json
import math
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "2026-12-16-completion"))
sys.path.insert(0, str(HERE.parent / "2026-12-16-convergence"))
from anchor import anchor
from normal_rational import basis, dyadic
from slip_space import chain, require, saved

FM = 10**15
START = 830
LAST = 4156
SURFACE = {
    "minus": "2d133beae822965b912e5114a7c5493ee014201c640e97aaf7d19c693aa3258a",
    "plus": "b2353a540b223cbeb6409774067615d6c8b8fd83a36219e3640ae247aaa6f25a",
}
COLUMNS = ("max_node_fm", "normal_rms_fm", "tangent_rms_fm", "jump_rms_fm", "jump_ppb")


def up(n, d):
    require(n >= 0 and d > 0, "invalid squared ratio")
    return math.isqrt((n - 1) // d) + 1 if n else 0


def norms(jump, ix):
    # Exact Lagrange mass matrix for two half-square P4 triangles. The
    # shared edge has zero measure, and the total reference area is one.
    mass, unit = basis()[1]
    v = jump[ix]
    return (v * (mass @ v)).sum(axis=(0, 1)), unit


def measure(field, ref, ids, other, ix):
    # Convert both *displacement* arrays before differencing. Never use
    # stored rounded jump differences for the actual comparison.
    pair, d = dyadic(np.concatenate((field, ref)))
    a, b = pair.reshape(2, -1, 3)
    diff = a - b
    total = int((diff * diff).sum(axis=1).max())
    (x, y, z), m = norms(diff[ids] - diff[other], ix)
    scale = sum(norms(b[ids] - b[other], ix)[0])
    return [
        up(total * FM**2, d**2),
        up(z * FM**2, m * d**2),
        up((x + y) * FM**2, m * d**2),
        up((x + y + z) * FM**2, m * d**2),
        up((x + y + z) * 10**18, scale),
    ]


def reference(folder, base, side, ids, other, ix, free, imposed):
    path = folder / f"surface-{side}.npz"
    require(
        hashlib.sha256(path.read_bytes()).hexdigest() == SURFACE[side],
        "different adaptive history",
    )
    head, jumps = anchor(base, side)
    with np.load(path, allow_pickle=False) as src:
        for name, v in zip(("ids", "other", "ix"), (ids, other, ix), strict=True):
            np.testing.assert_array_equal(src[name], v)
        np.testing.assert_array_equal(jumps, src["jump"][829:857])
        tail = src["u"]
        metrics = src["metrics"]
        require(
            tail.shape == (3299, 750)
            and metrics.shape == (3299, 4)
            and np.isfinite(metrics).all()
            and (metrics[:, 0] >= 0).all()
            and metrics[:, 0].max() < 1e-10,
            "incomplete adaptive run",
        )
        nodes = tail.reshape(-1, 250, 3)
        require(
            np.max(np.abs(nodes[:, ids] - nodes[:, other] - src["jump"][857:])) < 1e-15,
            "invalid pairing",
        )
    fields = np.vstack([head, tail])
    require(
        fields.shape == (3327, 750)
        and fields.dtype == np.float64
        and np.isfinite(fields).all(),
        "missing fields",
    )
    np.testing.assert_array_equal(
        fields[:, ~free], imposed.reshape(LAST, 750)[START - 1 :, ~free]
    )
    return fields


def compare(base, folder, side):
    g = chain.geometry()
    _clock, _, u, ids, other, ix, *_ = chain.sources(g, side)
    chain.check_layout(g, ids, other, ix)
    free = np.isnan(g.constraint)
    require(free.sum() == 600, "wrong constraints")
    ref = reference(folder, base, side, ids, other, ix, free, u)
    checks = {}
    for depth in (5, 6, 4):
        record, path = saved(base, side, depth, ix, u, free)
        require(
            path.shape == (LAST, 750)
            and path.dtype == np.float64
            and np.isfinite(path).all(),
            "bad candidate",
        )
        rows = [
            measure(v, r, ids, other, ix)
            for v, r in zip(path[START - 1 :], ref, strict=True)
        ]
        peaks = {
            k: max([v[j], -i] for i, v in enumerate(rows, START))
            for j, k in enumerate(COLUMNS)
        }
        for pair in peaks.values():
            pair[1] *= -1
        print(side, depth, peaks, flush=True)
        checks[str(depth)] = {"source": record, "peaks": peaks, "rows": rows}
    return checks


def generate(base, folder):
    return {
        "start": START,
        "end": LAST,
        "columns": list(COLUMNS),
        "surface": SURFACE,
        "sides": {k: compare(base, folder, k) for k in ("plus", "minus")},
    }


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("base", type=Path)
    p.add_argument("folder", type=Path)
    p.add_argument("--out", type=Path)
    args = p.parse_args()
    if not __debug__:
        p.error("enable assertions")
    data = generate(args.base, args.folder)
    if args.out:
        with args.out.open("xb") as f:
            f.write(
                gzip.compress(
                    json.dumps(data, separators=(",", ":"), allow_nan=False).encode(),
                    mtime=0,
                )
            )
    else:
        require(
            data
            == json.loads(
                gzip.decompress((HERE / "displacement.json.gz").read_bytes())
            ),
            "different results",
        )
