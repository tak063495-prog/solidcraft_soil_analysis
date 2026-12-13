"""Locate which stage changed the alignment of cumulative C-01 plastic dissipation."""

import argparse
import math
from pathlib import Path

import numpy as np
from assess import GRID, STAGES, metric
from boundary_reaction import dyadic
from closed_audit import BASE, stage_verdict
from closed_comparison import CAPPED
from dissipation_origin import grid as read_grid
from fixed_transfer import folder
from route_report import HASHES, LEVELS, read, replay, require, sha
from uniform import save

FIELD = "plastic_dissipation"
POINTS = 32


def product(x, y):
    return float(np.vdot(x, y))


def norm(x):
    return float(np.linalg.norm(x))


def alignment(x, y):
    scale = norm(x) * norm(y)
    return product(x, y) / scale if scale > 0 else None


def check_sum(terms, target, scale):
    values = list(terms)
    budget = max(scale, math.fsum(map(abs, values)))
    require(
        abs(math.fsum(values) - target) <= 5e-13 * budget, "unbalanced inner product"
    )


def partition(pair, origin):
    """Use an unchanged stage-start offset at every sample of the current stage."""
    require(
        pair.ndim == 3
        and pair.shape[0] == 2
        and origin.shape == (2, pair.shape[2])
        and pair.shape[1] > 0
        and pair.shape[2] > 0
        and np.isfinite(pair).all()
        and np.isfinite(origin).all(),
        "invalid grid",
    )
    offset = np.broadcast_to(origin[:, None, :], pair.shape)
    inc = pair - offset
    terms = {
        "start_start": product(offset[0], offset[1]),
        "start_increment": product(offset[0], inc[1]),
        "increment_start": product(inc[0], offset[1]),
        "increment_increment": product(inc[0], inc[1]),
    }
    total = product(*pair)
    check_sum(terms.values(), total, norm(pair[0]) * norm(pair[1]))
    return {
        "dot": total,
        "dot_parts": terms,
        "cumulative_cosine": alignment(*pair),
        "increment_cosine": alignment(*inc),
        "increment_norm": [norm(x) for x in inc],
        "end_norm": [norm(x[-1]) for x in pair],
        "end_uniform_projection": [
            math.fsum(x[-1]) / math.sqrt(x.shape[1]) for x in pair
        ],
    }


def changes(before, after, stages=STAGES, grid=GRID):
    """Symmetrically allocate a change in the inner product to stages of origin."""
    require(
        before.shape == after.shape
        and before.ndim == 3
        and before.shape[:2] == (3, len(stages) * grid)
        and min(before.shape) > 0
        and before.dtype == after.dtype == np.float64
        and len(set(stages)) == len(stages)
        and np.isfinite(before).all()
        and np.isfinite(after).all(),
        "incompatible grids",
    )
    values, unit = dyadic(np.stack([before, after]))
    before, after = values[:, :-1] - values[:, 1:]
    # Save the exact integer products. The symmetric split divides by two.
    denominator = 2 * unit * unit
    shift = after - before
    earlier = {}
    result = {}
    left = np.zeros_like(shift[:, 0])
    for i, name in enumerate(stages):
        sl = slice(i * grid, (i + 1) * grid)
        both = before[:, sl] + after[:, sl]
        diff = shift[:, sl] - left[:, None]
        terms = {}
        for source, field in [*earlier.items(), (name, diff)]:
            part = np.broadcast_to(field, both.shape)
            terms[source] = [np.vdot(part[0], both[1]), np.vdot(both[0], part[1])]
        target = 2 * (np.vdot(*after[:, sl]) - np.vdot(*before[:, sl]))
        require(
            sum(sum(v) for v in terms.values()) == target,
            "inexact change of inner product",
        )
        result[name] = {
            "dot_change": target / denominator,
            "denominator_power_of_two": denominator.bit_length() - 1,
            "numerator": str(target),
            "by_origin_numerators": {k: list(map(str, v)) for k, v in terms.items()},
            "by_origin": {k: [x / denominator for x in v] for k, v in terms.items()},
        }
        earlier[name] = diff[:, -1:, :]
        left = shift[:, sl][:, -1]
    return result


def extract(report, paths):
    require(
        report["verdict"] == stage_verdict(report) and report["verdict"]["complete"],
        "incomplete or inconsistent report",
    )
    series = []
    for n, path in zip(LEVELS, paths, strict=True):
        entry = report["levels"][str(n)]
        require(sha(path / "input.json") == entry["input_sha256"], "different input")
        h = replay(path, entry)
        values = read_grid(path / "dissipation.jsonl", entry)
        require(
            np.array_equal(values, h.grid(FIELD, GRID)), "different dissipation records"
        )
        series.append(values)
    return np.stack(series)


def measure(data, scores):
    require(
        data.shape == (3, GRID * len(STAGES), POINTS)
        and np.isfinite(data).all()
        and not data[:, :GRID].any()
        and np.all(np.diff(data, axis=1) >= 0),
        "invalid cumulative dissipation",
    )
    require(metric(FIELD, *data) == scores["common"], "different overall scores")
    pair = data[:-1] - data[1:]
    stages = {}
    for i, name in enumerate(STAGES):
        sl = slice(i * GRID, (i + 1) * GRID)
        record = scores["by_stage"][name]
        require(
            record == {"points": GRID, **metric(FIELD, *data[:, sl])},
            "different stage scores",
        )
        start = pair[:, i * GRID - 1] if i else np.zeros((2, POINTS))
        item = partition(pair[:, sl], start)
        require(
            item["cumulative_cosine"] == record["cosine"], "different cumulative cosine"
        )
        stages[name] = {**item, "meets": record["meets"]}
    return stages


def compare(work, test, report_path):
    original = read(BASE)
    trial = read(report_path)
    require(
        sha(BASE) == HASHES["original"] == trial["baseline_sha256"]
        and all(
            original["levels"][str(n)]["input_sha256"]
            == trial["levels"][str(n)]["input_sha256"]
            for n in LEVELS
        ),
        "different control",
    )
    a = extract(original, [folder(work, "original", n) for n in LEVELS])
    b = extract(trial, [test / f"closed-{n}" for n in LEVELS])
    require(np.array_equal(a[:, : 3 * GRID], b[:, : 3 * GRID]), "changed prefix")
    old = measure(a, original["fields"][FIELD])
    new = measure(b, trial["fields"][FIELD])
    terms = changes(a, b)
    for stage, item in terms.items():
        before, after = old[stage]["dot"], new[stage]["dot"]
        check_sum([after, -before], item["dot_change"], abs(after) + abs(before))
    return {
        "base_sha256": sha(BASE),
        "trial_sha256": sha(report_path),
        "norm_unit": "kPa m",
        "dot_unit": "(kPa m)^2",
        "original": old,
        "trial": new,
        "change": terms,
    }


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("work", type=Path)
    cli.add_argument("test", type=Path)
    cli.add_argument("output", type=Path)
    cli.add_argument("--report", type=Path, default=CAPPED)
    cli.add_argument("--check", action="store_true")
    args = cli.parse_args()
    data = compare(args.work, args.test, args.report)
    if args.check:
        require(data == read(args.output), "different dissipation partition")
    else:
        save(args.output, data)
