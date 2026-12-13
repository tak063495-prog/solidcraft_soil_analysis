"""Choose one common set of leaves for two independently replayed closed P4 histories."""

import argparse
import base64
import json
from pathlib import Path

import map_data
import numpy as np
from blend_frame import history
from coefficient_gap import PAD
from common_mesh import verify_saved
from onset import BATCH
from slip_area import CASES, HERE, ROUND_M, digest, patches
from spatial import LIMIT

MAX = 13
TARGET = 0.00096
UNIT = 4**MAX
ROOTS = np.array([2, 3], dtype=np.int64)
STARTS = 2 * 4 ** np.arange(MAX + 2, dtype=np.int64)
REPORT = HERE / "common-mesh.json"


def load_paths():
    previous = verify_saved()
    series = json.loads(map_data.build())
    paths = []
    for name in CASES:
        frames = series[name.split("-")[0]]
        assert [r["step"] for r in frames] == [
            r["step"] for r in previous[name]["rows"]
        ]
        u = np.asarray([r["jump"] for r in frames])
        r = np.asarray([r["radius"] for r in frames])
        lower = np.asarray([r["lower"] * 1e-9 for r in frames])
        assert np.all(lower >= 0) and np.array_equal(
            lower == 0, [f["step"] == 829 for f in frames]
        )
        paths.append((u, r, lower))
    return paths


def parts(codes):
    """Roots 2 and 3. Each pair of trailing bits identifies one of four children."""
    assert codes.ndim == 1 and codes.dtype.kind in "iu"
    assert np.all((codes >= 2) & (codes < STARTS[-1]))
    levels = np.searchsorted(STARTS, codes, side="right") - 1
    faces = (codes >> (levels * 2)) - 2
    assert np.all((faces == 0) | (faces == 1))
    return faces, levels


def blocks(codes):
    """Reconstruct the basis directly from the branch numbers, in bounded batches."""
    faces, levels = parts(codes)
    root, children = patches()
    for face in range(2):
        where = np.flatnonzero(faces == face)
        for start in range(0, len(where), BATCH):
            idx = where[start : start + BATCH]
            d = levels[idx]
            basis = np.broadcast_to(root, (len(idx), 15, 15)).copy()
            for k in range(1, int(d.max()) + 1):
                selected = d >= k
                child = (codes[idx[selected]] >> (2 * (d[selected] - k))) & 3
                basis[selected] = children[child] @ basis[selected]
            yield idx, face, basis, 0.5 / 4.0**d


def pack(codes, skipped):
    """One byte per leaf. Zero-support leaves stay in the geometric partition."""
    assert codes.shape == skipped.shape and skipped.dtype == bool
    _, levels = parts(codes)
    width = 4 ** (MAX - levels)
    start = (codes - STARTS[levels]) * width
    order = np.argsort(start, kind="stable")
    assert np.array_equal(start[order], np.cumsum(width[order]) - width[order])
    assert int(width.sum()) == 2 * UNIT
    seq = (levels | (skipped.astype(int) << 7))[order].astype("u1")
    return base64.b64encode(seq.tobytes()).decode("ascii")


def unpack(raw):
    seq = np.frombuffer(base64.b64decode(raw, validate=True), dtype="u1")
    depth = (seq & 127).astype(np.int64)
    if not len(seq) or np.any(depth > MAX):
        raise ValueError("invalid leaf depths")
    width = 4 ** (MAX - depth)
    end = width.cumsum()
    if end[-1] != 2 * UNIT or np.any(end % width):
        raise ValueError("leaves do not tile the two faces")
    codes = STARTS[depth] + end // width - 1
    return codes, seq >= 128


def costs(codes, paths, stop=None):
    n = sum(len(r) for _, r, _ in paths)
    cost = np.zeros((n, len(codes)))
    empty = np.ones(len(codes), dtype=bool)
    for idx, face, basis, area in blocks(codes):
        if stop and stop.exists():
            raise RuntimeError("stop requested")
        start = 0
        for jumps, radii, lower in paths:
            values = history(basis, jumps[:, face], radii, len(radii))
            assert np.isfinite(values).all() and np.all(values[:, :, 2:] >= 0)
            zero = np.all(values == 0, axis=2)
            empty[idx] &= np.all(zero, axis=0)
            defined = lower > 0
            budget = TARGET * lower[defined] - ROUND_M
            assert np.all(budget > 0)
            block = np.empty(zero.shape)
            block[defined] = 2 * PAD * values[defined, :, 3] * area / budget[:, None]
            block[~defined] = 2 * (~zero[~defined])
            cost[start : start + len(radii), idx] = block
            start += len(radii)
    return cost, empty


def choose(codes, cost):
    """Rank by contribution on overspent steps only. Re-evaluate after each batch."""
    assert (
        cost.ndim == 2
        and cost.shape[1] == len(codes)
        and np.all(cost >= 0)
        and np.isfinite(cost).all()
    )
    excess = cost.sum(axis=1) - 1
    if excess.max() <= 0:
        return np.empty(0, dtype=int)
    eligible = parts(codes)[1] < MAX
    score = cost[excess > 0].max(axis=0)
    available = np.flatnonzero(eligible & (score > 0))
    if not available.size:
        return available
    limit = min(BATCH, max(4, len(codes) // 8))
    # Deterministic tie break, including both faces at the first level.
    order = available[np.lexsort((codes[available], -score[available]))[:limit]]
    count = int(np.searchsorted(np.cumsum(score[order]), 1.2 * excess.max()) + 1)
    return order[:count]


def search(paths, stop=None):
    assert 0 < TARGET < LIMIT
    codes = ROOTS.copy()
    cost, empty = costs(codes, paths, stop)
    log = []
    while True:
        idx = choose(codes, cost)
        worst = float(np.max(cost.sum(axis=1)))
        log.append(
            {
                "leaves": len(codes),
                "active": int(np.sum(~empty)),
                "maximum": worst,
                "split": len(idx),
            }
        )
        if len(log) % 10 == 1 or not len(idx):
            print(len(log), log[-1], flush=True)
        if not len(idx):
            break
        keep = np.ones(len(codes), dtype=bool)
        keep[idx] = False
        children = (4 * codes[idx, None] + np.arange(4)).ravel()
        new, unused = costs(children, paths, stop)
        codes = np.concatenate([codes[keep], children])
        cost = np.column_stack([cost[:, keep], new])
        empty = np.concatenate([empty[keep], unused])
    return {
        "reference_sha256": digest(REPORT),
        "target": TARGET,
        "limit": LIMIT,
        "max_depth": MAX,
        "rounds": log,
        "leaves": pack(codes, empty),
        "met_target": worst <= 1,
        "full_history_relative_upper": None,
        "passed": False,
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output", type=Path)
    parser.add_argument("--check", action="store_true")
    args = parser.parse_args()
    result = search(load_paths(), args.output.with_suffix(".stop"))
    if args.check:
        assert result == json.loads(args.output.read_bytes())
    else:
        with args.output.open("x", encoding="utf8", newline="\n") as f:
            print(json.dumps(result, indent=2, allow_nan=False), file=f)
