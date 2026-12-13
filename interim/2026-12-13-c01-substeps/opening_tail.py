"""Trace the lost endpoint-work margin back through the pre-opening updates."""

import argparse
import math
from pathlib import Path

import numpy as np
from boundary_reaction import decompose, dyadic
from matched_audit import GRID, HERE, LEVELS, STAGES, audit, read, require, save, sha
from opening_work import KEYS, frozen_start

LABELS = (*KEYS[:-1], "stored_residual")


def extreme(values):
    total = values.sum(axis=tuple(range(1, values.ndim)))
    return {
        "negative": int(total.argmin()) + 1 if total.min() < 0 else None,
        "positive": int(total.argmax()) + 1 if total.max() > 0 else None,
    }


def attribute(values, first):
    """Decompose the exact difference of two squared-distance margins."""
    require(
        values.ndim == 5
        and values.shape[:3] == (2, 3, 4)
        and values.shape[4] > 0
        and 0 < first < values.shape[3]
        and np.array_equal(values[0, :, :, 0], values[1, :, :, 0]),
        "different entry work or invalid shape",
    )
    require(
        np.all(values[:, :, :, first:] == values[:, :, :, first : first + 1]),
        "work changes after full opening",
    )
    x, unit = dyadic(values)
    residual = x[:, :, 3] - x[:, :, :3].sum(axis=2)
    x[:, :, 3] = residual
    work = x.sum(axis=2)
    ref, trial = work[:, :, 1:]
    before, after, per_level = decompose(work[:, :, 1:])
    a, b, c = ref
    p, q, r = trial
    first_sum = (a - b) + (p - q)
    last_sum = (b - c) + (q - r)
    weight = np.stack([first_sum, -first_sum - last_sum, last_sum])
    # Change in work at sample j persists in every later observation.
    tail = weight[:, ::-1].cumsum(axis=1)[:, ::-1]
    change = x[1] - x[0]
    origins = np.diff(change, axis=2) * tail[:, None]
    observed = change[:, :, 1:] * weight[:, None]
    require(
        np.array_equal(origins.sum(axis=2), observed.sum(axis=2))
        and list(origins.sum(axis=(1, 2, 3))) == per_level
        and not origins[:, :, first:].any()
        and origins.sum() == after - before,
        "unbalanced attribution",
    )
    total = origins.sum(axis=(0, 1))
    seen = observed.sum(axis=(0, 1))
    scale = unit * unit
    coarse = (a - b) ** 2 - (b - c) ** 2
    fine = (p - q) ** 2 - (q - r) ** 2
    require(np.array_equal(fine - coarse, seen), "different change")
    terms = origins.sum(axis=(2, 3))
    carry = seen[first - 1 :].sum()
    return {
        "denominator_power": scale.bit_length() - 1,
        "exact": {
            "before": str(before),
            "after": str(after),
            "levels_components": [list(map(str, row)) for row in terms],
        },
        "margin": [before / scale, after / scale],
        "level_components": (terms / scale).tolist(),
        "components": (terms.sum(axis=0) / scale).tolist(),
        "levels": (terms.sum(axis=1) / scale).tolist(),
        "origin_extremes": extreme(total),
        "observation_extremes": extreme(seen),
        "tail_change": carry / scale,
        "before_tail_change": (after - before - carry) / scale,
        "first_fully_open": first,
        "repeat_count": values.shape[3] - first,
        "peak_balance_error": max(abs(residual).flat) / unit,
        "by_point": (total.sum(axis=0) / scale).tolist(),
        "updates": [
            {
                "sample": i + 1,
                "origin": total[i].sum() / scale,
                "observed": seen[i].sum() / scale,
                "levels": (origins[:, :, i].sum(axis=(1, 2)) / scale).tolist(),
                "components": (origins[:, :, i].sum(axis=(0, 2)) / scale).tolist(),
            }
            for i in range(first)
        ],
    }


def measure(original, trial):
    histories = {}
    report = audit(original, trial, opening_slip=True, histories=histories)
    target = HERE / "opening-slip.json"
    require(read(target) == report, "unexpected comparison")
    start = STAGES.index("open") * GRID

    def rows(key):
        return np.stack(
            [
                [
                    histories[n][s].grid(key, GRID)[start - 1 : start + GRID]
                    for n in LEVELS
                ]
                for s in range(2)
            ]
        )

    values = np.stack([rows(key) for key in KEYS], axis=2)
    states = rows("contact_status")
    first = [
        frozen_start(states[i, :, 1:], values[i, :, :, 1:].transpose(1, 0, 2, 3)) + 1
        for i in range(2)
    ]
    require(
        first[0] == first[1] and np.array_equal(states[0], states[1]),
        "different opening sequence",
    )
    out = attribute(values, first[0])
    for margin, info in zip(
        out["margin"],
        (read(HERE / "opening-75.json"), report["opening_slip"]),
        strict=True,
    ):
        row = info["fields"]["endpoint_work"]["by_stage"]["open"]
        a, b = row["coarse_norm"] ** 2, row["fine_norm"] ** 2
        require(
            math.isclose(margin, a - b, abs_tol=1e-12 * (a + b)),
            "changed endpoint work",
        )
    return {
        "source": sha(target),
        "reference": report["reference"],
        "levels": list(LEVELS),
        "components": list(LABELS),
        "opening": out,
    }


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    for key in ("original", "trial", "output"):
        cli.add_argument(key, type=Path)
    cli.add_argument("--check", action="store_true")
    a = cli.parse_args()
    data = measure(a.original, a.trial)
    if a.check:
        require(read(a.output) == data, "different attribution")
    else:
        save(a.output, data)
    print(data["opening"]["margin"], data["opening"]["origin_extremes"])
