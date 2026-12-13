"""Separate physical and numerical work differences on the held-out opening path."""

import argparse
import math
from pathlib import Path

import numpy as np
from assess import GRID, STAGES, metric
from boundary_reaction import dyadic
from current_audit import replay
from dissipation_carry import measure as carry
from paired_floor import FLOOR, PAIRED, checked_pair, destination, output
from uniform import HERE, LEVELS, read, require, save, sha

KEYS = (
    "elastic_energy",
    "plastic_dissipation",
    "numerical_dissipation",
    "endpoint_work",
)
START = STAGES.index("open") * GRID


def frozen_start(states, channels):
    require(
        states.shape == (3, GRID, 32) and np.isin(states, [0, 1, 2]).all(),
        "invalid contact states",
    )
    opened = np.all(states == 0, axis=(0, 2))
    fully = np.flatnonzero(opened)
    require(len(fully) and np.all(opened[fully[0] :]), "no persistent opening")
    start = int(fully[0])
    require(
        channels.shape == (4, 3, GRID, 32)
        and np.all(channels[:, :, start:] == channels[:, :, start : start + 1]),
        "work changes while fully open",
    )
    return start


def decomposition(values, first):
    """Keep exact residuals of the stored work identity as a fourth channel."""
    require(
        values.shape == (4, 3, GRID, 32) and 0 <= first < GRID,
        "unexpected work histories",
    )
    (elastic, plastic, numerical, endpoint), scale = dyadic(values)
    residual = endpoint - (elastic + plastic + numerical)
    parts = np.stack((elastic, plastic, numerical, residual))
    result = {
        "order": [*KEYS[:3], "stored_balance_residual"],
        "denominator_power_of_two": 2 * (scale.bit_length() - 1),
        "maximum_absolute_residual": max(abs(residual).flat) / scale,
    }
    for step, name in enumerate(("coarse", "fine")):
        deltas = parts[:, step + 1] - parts[:, step]
        diff = endpoint[step + 1] - endpoint[step]
        require(
            np.array_equal(deltas.sum(axis=0), diff), "different endpoint increments"
        )
        gram = [[sum((a * b).flat) for a in deltas] for b in deltas]
        norm2 = sum((diff**2).flat)
        early = sum((diff[:first] ** 2).flat)
        terminal = sum((diff[first] ** 2).flat)
        require(
            early + (GRID - first) * terminal == norm2, "incorrect constant-tail sum"
        )
        require(sum(map(sum, gram)) == norm2, "incorrect component sum")
        result[name] = {
            "gram_numerators": [[str(x) for x in row] for row in gram],
            "total_numerator": str(norm2),
            "before_fully_open_numerator": str(early),
            "single_fully_open_numerator": str(terminal),
            "tail_fraction": 1 - early / norm2 if norm2 else None,
            "plastic_numerical_cosine": gram[1][2] / math.sqrt(gram[1][1] * gram[2][2])
            if gram[1][1] and gram[2][2]
            else None,
        }
    return result


def measure(work, report, where):
    data = read(report)
    require(data["verdict"]["complete"], "incomplete work comparison")
    histories = [replay(where(work, n), data["levels"][str(n)]) for n in LEVELS]

    def series(k):
        return np.stack([h.grid(k, GRID)[START - 1 : START + GRID] for h in histories])

    histories_work = np.stack([series(k) for k in KEYS])
    rows = histories_work[:, :, 1:]
    first = frozen_start(series("contact_status")[:, 1:], rows)
    exact = decomposition(rows, first)
    metrics = {}
    for k, all_values in zip(KEYS, histories_work, strict=True):
        totals = metric(k, *all_values[:, 1:])
        require(
            data["fields"][k]["by_stage"]["open"] == {"points": GRID, **totals},
            "changed opening score",
        )
        metrics[k] = {
            "entry": metric(k, *all_values[:, 0]),
            "end": metric(k, *all_values[:, -1]),
            "stage": totals,
        }
    for name in ("coarse", "fine"):
        square = int(exact[name]["total_numerator"]) / (
            1 << exact["denominator_power_of_two"]
        )
        require(
            math.isclose(
                math.sqrt(square),
                metrics["endpoint_work"]["stage"][name + "_norm"],
                rel_tol=1e-12,
            ),
            "different work norm",
        )
    return {
        "source_sha256": sha(report),
        "full_open_sample": first + 1,
        "fully_open_count": GRID - first,
        "metrics": metrics,
        **exact,
    }


def comparison(work):
    checked_pair(work)
    earlier = carry(work, FLOOR, destination)
    require(
        earlier == read(HERE / "dissipation-carry.json")["after"],
        "different control history",
    )
    return {
        "before": measure(work, FLOOR, destination),
        "after": measure(work, PAIRED, output),
        "subsequent_dissipation": carry(work, PAIRED, output),
    }


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("work", type=Path)
    cli.add_argument("out", type=Path)
    args = cli.parse_args()
    save(args.out, comparison(args.work.resolve()))
