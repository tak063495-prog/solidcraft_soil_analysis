"""Measure cancellation between opening and recontact in the original work traces."""

import argparse
import json
import math
from pathlib import Path

import numpy as np
from boundary_reaction import dyadic
from local_work_audit import (
    GRID,
    HERE,
    KEYS,
    LEVELS,
    PAIRS,
    RUNS,
    audit,
    read,
    require,
    sha,
)

TERMS = ("self", "pre_opening", "opening_cap", "opening_other", "recontact_other")
VARIANTS = ("original", "without_recontact", "without_opening", "without_both")


def cosine(a, b):
    aa = (a * a).sum()
    bb = (b * b).sum()
    ab = (a * b).sum()
    if aa == 0 or bb == 0:
        return None
    return math.copysign(math.sqrt((ab * ab) / (aa * bb)), ab)


def split(work, cap, scale):
    """Adjacent-level differences at pre-opening, pre-recontact and all recontact samples."""
    require(
        work.shape == cap.shape and work.ndim == 2 and len(work) > 2, "short history"
    )
    pre = work[0]
    opening = cap[1] - cap[0]
    other = work[1] - pre - opening
    step = cap[2:] - cap[1]
    remainder = work[2:] - work[1] - step
    gap = work[2:]
    components = np.stack(
        [-step * v for v in (step, 2 * pre, 2 * opening, 2 * other, 2 * remainder)],
        axis=-1,
    )
    change = (gap - step) ** 2 - gap**2
    require(np.array_equal(components.sum(axis=-1), change), "unbalanced work terms")
    by_point = change.sum(axis=0)
    point = int(np.argmax(abs(by_point)))
    repeated = np.broadcast_to(opening, step.shape)
    return {
        "change": change.sum() / scale,
        "terms": dict(
            zip(TERMS, [x / scale for x in components.sum(axis=(0, 1))], strict=True)
        ),
        "cap_cosine": cosine(repeated, step),
        "largest_absolute_change": {
            "point_zero_based": point,
            "change": by_point[point] / scale,
        },
        "by_point": [v / scale for v in by_point],
    }, (gap, gap - step, gap - opening, gap - opening - step)


def study(data, grid):
    require(
        data.ndim == 5
        and data.shape[:3] == (3, 2, 4 * grid)
        and grid > 0
        and data.shape[3] > 0
        and data.shape[-1] == len(KEYS)
        and np.isfinite(data).all()
        and np.array_equal(data[:, 0, : 3 * grid], data[:, 1, : 3 * grid]),
        "incompatible histories",
    )
    idx = [2 * grid - 1, 3 * grid - 1, *range(3 * grid, 4 * grid)]
    ints, unit = dyadic(
        data[:, :, idx][:, :, :, :, [KEYS.index("work"), KEYS.index("pressure")]]
    )
    scale = unit**2
    gaps = ints[:-1] - ints[1:]
    out = {}
    for j, name in enumerate(RUNS):
        rows = {}
        tables = []
        for i, label in enumerate(PAIRS):
            v = gaps[i, j]
            rows[label], variants = split(v[..., 0], v[..., 1], scale)
            tables.append(variants)
        metrics = {}
        for variant, a, b in zip(VARIANTS, *tables, strict=True):
            metrics[variant] = {
                "norms": [math.sqrt((x * x).sum() / scale) for x in (a, b)],
                "max_absolute": [abs(x).max() / unit for x in (a, b)],
                "end_norms": [math.sqrt((x[-1] ** 2).sum() / scale) for x in (a, b)],
                "cosine": cosine(a, b),
            }
        out[name] = {"pairs": rows, "variants": metrics}
    return out


def verify(report, old):
    for j, name in enumerate(RUNS):
        for i, label in enumerate(PAIRS):
            row = old["pairs"][label]
            for expected, variant in (
                ("norms", "original"),
                ("pressure_removed_after_start", "without_recontact"),
            ):
                require(
                    report[name]["variants"][variant]["norms"][i] == row[expected][j],
                    "different reference norm",
                )


def measure(work, control, weighted):
    samples = {}
    prior = audit(work.resolve(), control, weighted, LEVELS, full_samples=samples)
    path = HERE / "local-work.json"
    require(prior == read(path), "changed work traces")
    out = study(np.stack([samples[n] for n in LEVELS]), GRID)
    verify(out, prior)
    return {"source": sha(path), "runs": out}


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    for key in ("work", "control", "weighted", "output"):
        cli.add_argument(key, type=Path)
    cli.add_argument("--check", action="store_true")
    a = cli.parse_args()
    report = measure(a.work, a.control, a.weighted)
    raw = (json.dumps(report, indent=2, allow_nan=False) + "\n").encode()
    if a.check:
        require(a.output.read_bytes() == raw, "changed pressure comparison")
    else:
        with a.output.open("xb") as f:
            f.write(raw)
