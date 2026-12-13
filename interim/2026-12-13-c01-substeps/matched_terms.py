"""Separate level and sample contributions to the loss of eight C-01 stage tests."""

import argparse
import math
from pathlib import Path

import numpy as np
from boundary_reaction import decompose, dyadic
from matched_audit import GRID, HERE, LEVELS, STAGES, audit, read, require, save, sha

WORK = "plastic_dissipation"


def split(samples):
    """Exact squared norm margins, with a common denominator across blocks."""
    require(
        samples.ndim >= 4
        and samples.shape[:2] == (2, 3)
        and samples.shape[2] > 0
        and samples.size > 0,
        "invalid work histories",
    )
    scale = 1
    rows = []
    for off in range(0, samples.shape[2], 8):
        block, unit = dyadic(samples[:, :, off : off + 8])
        scale = max(scale, unit * unit)
        for j in range(block.shape[2]):
            initial, final, parts = decompose(block[:, :, j])
            rows.append((unit * unit, [initial, final, *parts]))
    values = np.array(
        [[v * (scale // d) for v in vec] for d, vec in rows], dtype=object
    )
    sums = values.sum(axis=0)
    require(
        all(sum(row[2:]) == row[1] - row[0] for row in values)
        and sum(sums[2:]) == sums[1] - sums[0],
        "unbalanced samples",
    )
    worst = int(np.argmin(values[:, 1] - values[:, 0]))
    adverse = int(np.argmin(sums[2:]))
    return {
        "denominator_power": scale.bit_length() - 1,
        "numerators": [str(t) for t in sums],
        "margin": [v / scale for v in sums[:2]],
        "by_level": [v / scale for v in sums[2:]],
        "most_negative_level": LEVELS[adverse] if sums[adverse + 2] < 0 else None,
        "worst_sample": worst + 1 if values[worst, 1] < values[worst, 0] else None,
        "samples": [[v / scale for v in row] for row in values],
    }


def verify(row, metrics):
    require(len(row["samples"]) == GRID, "short series")
    for actual, expected in zip(row["margin"], metrics, strict=True):
        a, b = expected["coarse_norm"] ** 2, expected["fine_norm"] ** 2
        require(
            math.isclose(actual, a - b, rel_tol=1e-12, abs_tol=1e-12 * (a + b)),
            "different squared margin",
        )


def measure(original, root):
    histories = {}
    report = audit(original, root, histories=histories)
    path = HERE / "matched.json"
    require(report == read(path), "changed matched study")
    prior = read(HERE / "opening-75.json")
    after = report["matched"]
    exceptions = after["verdict"]["exceptions"]
    entries = [(name, stage) for name, stages in exceptions.items() for stage in stages]
    entries.extend((WORK, s) for s in ("open", "recontact"))
    rows = []
    for name, stage in entries:
        j = STAGES.index(stage)
        window = slice(j * GRID, (j + 1) * GRID)
        samples = np.stack(
            [
                [histories[n][side].grid(name, GRID)[window] for n in LEVELS]
                for side in range(2)
            ]
        )
        row = split(samples)
        metrics = [r["fields"][name]["by_stage"][stage] for r in (prior, after)]
        verify(row, metrics)
        row.update(field=name, stage=stage, metrics=metrics)
        rows.append(row)
        print(
            name,
            stage,
            row["most_negative_level"],
            row["worst_sample"],
            row["by_level"],
            flush=True,
        )
    return {
        "matched": sha(path),
        "reference": report["reference"],
        "levels": list(LEVELS),
        "rows": rows,
    }


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    for key in ("original", "root", "output"):
        cli.add_argument(key, type=Path)
    cli.add_argument("--check", action="store_true")
    a = cli.parse_args()
    result = measure(a.original, a.root)
    if a.check:
        require(result == read(a.output), "different margin attribution")
    else:
        save(a.output, result)
