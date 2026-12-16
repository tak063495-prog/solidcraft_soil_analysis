"""Spatial upper and lower bounds at the C-02 slip onset, on P8 and d6 paths."""

import argparse
import hashlib
from pathlib import Path

import numpy as np
from slip_axis import D, X, Y
from slip_disk import PREFIX
from slip_history import (
    CHILDREN,
    FACES,
    HASHES,
    HERE,
    P8,
    ROOT,
    U,
    accepted,
    check_layout,
    coefficients,
    cone,
    digest,
    geometry,
    groups,
    load,
    sources,
    spatial,
    subdivide,
    write,
)
from slip_radial import (
    COEFFICIENT_LIMIT,
    components,
    far,
    intersect,
    near,
    require,
    stack,
    step,
    sub,
)

BASE = 5
BANDS = ((830, 845, 10), (846, 869, 7), (870, 921, 6))
FIRST = PREFIX + 1
LAST = BANDS[-1][1]
PARENT = ROOT / "shear-6.json"
OUT = ROOT / "radial.json"
HEADER = "side,step,depth,diff_sq_min,diff_sq_max,ref_sq_min,ref_sq_max,signed_diff_sq_min,signed_diff_sq_max,signed_ref_sq_min,signed_ref_sq_max"


def oriented(p, d):
    """Rotate integer P4 control points exactly before scaling down once."""
    require(X**2 + Y**2 == D**2 and d > 0 and p.dtype == object, "wrong basis")
    x, y, z = p.transpose(1, 0, 2)
    raw = np.stack((X * x + Y * y, X * y - Y * x, D * z), axis=1) * U // (d * D)
    # The unrefined coefficients only enter the dyadic restriction.
    # Enforce the tighter bound for the cone test after restriction.
    require(all(abs(k) < 1 << 37 for k in raw.flat), "large coefficient")
    return raw.astype(np.int64)


def active(f, width):
    """Flag cells not proved inside both friction cones by convexity."""
    require(
        f.dtype == np.int64
        and f.min() > -COEFFICIENT_LIMIT
        and 0 < width <= 128
        and f.max() + width < COEFFICIENT_LIMIT,
        "unsafe cone",
    )
    x, y, p = f.transpose(2, 0, 1, 3)
    require(p.min() > 0, "not in compression")
    a, b = [np.maximum(abs(t), abs(t + width)) for t in (x, y)]
    return (4 * (a * a + b * b) > 9 * p * p).any(axis=(1, 2))


def prepare(six, side, stop):
    g = geometry()
    clock, _, u, ids, other, ix, *_ = sources(g, side)
    check_layout(g, ids, other, ix)
    paths = {
        "6": digest(six / side / "record.json"),
        "p8": digest(HERE / "traction-history.json"),
    }
    require(paths == load(PARENT)["sides"][side]["records"], "different saved paths")
    v = accepted(six, side, ix, 6)["u"]
    frames, probes = pair_inputs(
        g, clock, ids, other, ix, u, v, (P8, HERE / "duffy-6"), side, LAST, stop
    )
    return frames, paths, probes, g.positions[:, :2]


def pair_inputs(g, clock, ids, other, ix, u, v, folders, side, last, stop):
    require(
        len(u) == len(v) == len(clock) == 4156
        and np.all(clock[PREFIX - 1 : last, 0] == 1),
        "different shear grid",
    )
    frames = {}
    for i in range(1, last + 1):
        if i % 16 == 1 and stop.exists():
            raise InterruptedError("stop before next shear block")
        pair = [coefficients(t[i - 1], ids, other, ix) for t in (u, v)]
        if i <= PREFIX:
            require(
                all(cone(p)[0] == "inside" for p, _, _ in pair),
                "changed sticking prefix",
            )
            if i < PREFIX:
                continue
        frames[i] = subdivide(
            np.stack([oriented(p, d) for p, d, _ in pair], axis=1), BASE
        )
    anchors = groups(clock)["anchors"]
    samples = []
    for base in folders:
        with np.load(base / side / "principal.npz", allow_pickle=False) as file:
            np.testing.assert_array_equal(file["position"], g.positions)
            s = file["slip"]
        require(
            s.shape == (448, 72, 3) and not s[:, :, 2].any() and np.isfinite(s).all(),
            "bad samples",
        )
        samples.append(s[:, :, :2] @ (np.array([[X, -Y], [Y, X]]) / D) * U)
    probes = {
        int(i + 1): (a, b)
        for i, a, b in zip(anchors, *samples, strict=True)
        if FIRST <= i + 1 <= last
    }
    return frames, probes


def locate(points, depth):
    """Only descend along triangles containing each replay probe. Keep both edges."""
    count = len(points)
    idx = np.repeat(np.arange(count), 2)
    ids = np.tile(np.arange(2), count)
    verts = FACES[ids]
    children = np.array(CHILDREN) / 2
    for d in range(depth + 1):
        if d:
            verts = (children @ verts[:, None]).reshape(-1, 3, 2)
            idx = np.repeat(idx, 4)
            ids = (ids[:, None] * 4 + np.arange(4)).ravel()
        a, b, c = verts.transpose(1, 0, 2)
        w = np.linalg.solve(
            np.stack((b - a, c - a), axis=2), (points[idx] - a)[:, :, None]
        )[:, :, 0]
        keep = (w.min(1) >= -1e-10) & (w.sum(1) <= 1 + 1e-10)
        idx, ids, verts = idx[keep], ids[keep], verts[keep]
    require(len(np.unique(idx)) == count, "missing probe")
    return idx, ids


def signed_rows(state):
    return intersect(
        components(state.a.direction, state.x, state.y),
        sub(state.a.slip, state.b.slip),
    )


def check_probes(a, b, idx, cell, state):
    if not len(idx):
        return
    if state is None:
        require(max(abs(a[idx]).max(), abs(b[idx]).max()) <= 1, "nonzero skipped probe")
        return
    for values, (lo, hi) in (
        (a, state.a.slip),
        (b, state.b.slip),
        (a - b, signed_rows(state)),
    ):
        # The one-unit tolerance applies only to the independent floating replay.
        require(
            np.all(lo[cell] - 1 <= values[idx]) and np.all(values[idx] <= hi[cell] + 1),
            "missed point sample",
        )


def accumulate(state, f, width):
    """Return additive statistics. All field reductions use equal-area cells."""
    num = signed_rows(state)
    ref = state.b.slip
    # For the mean of each cell, s_x >= t_x-R. The P4 mean is the
    # unweighted mean of its fifteen Bernstein coefficients.
    mean_floor = (2 * f[:, 1, 0].sum(1) - 3 * (f[:, 1, 2] + width).sum(1)) // 30
    low = ref[0].copy()
    low[:, 0] = np.maximum(low[:, 0], mean_floor)
    mean_ref = intersect(ref, (low, ref[1]))
    parts = stack(state.x, state.y)
    field = (
        spatial(near(parts).ravel()),
        spatial(far(parts).ravel()),
        spatial(near(mean_ref).ravel()),
        spatial(far(ref).ravel()),
    )
    # Do not square subdomain integrals before adding the components.
    boxes = np.array([num, mean_ref])
    require(
        boxes.min() > -(1 << 30) and boxes.max() < (1 << 30) and len(f) <= 2 * 4**10,
        "unsafe reduction",
    )
    return field, boxes.sum(axis=2)


def squared_totals(sums):
    return tuple(
        sum(int(k) ** 2 for k in fn(box)) for box in sums for fn in (near, far)
    )


def band(frames, probes, points, first, last, depth, stop):
    flags = np.zeros(2 * 4**BASE, dtype=bool)
    for i in range(PREFIX, last + 1):
        flags |= active(frames[i], BASE + 1)
    keep = np.flatnonzero(flags)
    require(len(keep) > 0, "no active cells")
    idx, ids = locate(points, depth)
    count = 4 ** (depth - BASE)
    # Map full-mesh indices to compact rows. Unselected parents never slip.
    rank = np.cumsum(flags) - 1
    included = flags[ids // count]
    compact = rank[ids // count] * count + ids % count
    window = range(first, last + 1)
    checks = {i: probes[i] for i in window if i in probes}
    for a, b in checks.values():
        check_probes(a, b, idx[~included], None, None)
    totals = {i: [(0,) * 4, np.zeros((2, 2, 2), np.int64)] for i in window}
    size = max(1, 32768 // count)
    for offset in range(0, len(keep), size):
        selected = keep[offset : offset + size]
        left = offset * count
        current = (
            included & (compact >= left) & (compact < left + len(selected) * count)
        )
        previous = state = None
        for i in range(PREFIX, last + 1):
            if stop.exists():
                raise InterruptedError("stop before next radial step")
            f = subdivide(frames[i][selected], depth - BASE)
            state = step(f, depth + 1, previous, state)
            previous = f
            if i < first:
                continue
            if i in checks:
                check_probes(*checks[i], idx[current], compact[current] - left, state)
            fields, vectors = accumulate(state, f, depth + 1)
            totals[i][0] = tuple(
                a + b for a, b in zip(totals[i][0], fields, strict=True)
            )
            totals[i][1] += vectors
    rows = [
        (i, depth, *field, *squared_totals(vectors))
        for i, (field, vectors) in totals.items()
    ]
    return rows, {
        "first": first,
        "last": last,
        "depth": depth,
        "parents": len(keep),
        "probes": len(points) * len(checks),
    }


def run(six, work, output, check):
    path = output.with_suffix(".csv")
    require(
        output.suffix == ".json" and (check or not (output.exists() or path.exists())),
        "invalid output",
    )
    stop = work / "stop"
    report = {
        "source": digest(PARENT),
        "units_per_metre": U,
        "axes": [X, Y, D],
        "coarse_depth": BASE,
        "sides": {},
    }
    lines = [HEADER]
    for side in HASHES:
        frames, paths, probes, points = prepare(six, side, stop)
        bands = []
        for first, last, depth in BANDS:
            rows, info = band(frames, probes, points, first, last, depth, stop)
            bands.append(info)
            lines.extend(",".join(map(str, (side, *r))) for r in rows)
            print(side, info, flush=True)
        report["sides"][side] = {"records": paths, "bands": bands}
        del frames
    raw = ("\n".join(lines) + "\n").encode()
    if check:
        require(path.read_bytes() == raw, "changed radial integrals")
    else:
        with path.open("xb") as f:
            f.write(raw)
    report["csv"] = hashlib.sha256(raw).hexdigest()
    write(report, output, check)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("six", type=Path)
    parser.add_argument("work", type=Path)
    parser.add_argument("--output", type=Path, default=OUT)
    parser.add_argument("--check", action="store_true")
    args = parser.parse_args()
    run(**vars(args))
