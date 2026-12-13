"""Locate cancellation in the C-01 return-stage dissipation difference."""

import argparse
import json
import math
from pathlib import Path

import numpy as np
from assess import GRID, STAGES, metric
from uniform import HERE, LEVELS, level_dir, read, require, save, sha

NAME = "plastic_dissipation"
POINTS = 32


def grid(path, meta):
    require(sha(path) == meta["dissipation_sha256"], "wrong dissipation history")
    rows = []
    stage = 0
    progress = 0.0
    last = np.zeros(POINTS)
    with path.open("rb") as stream:
        for i, line in enumerate(stream, 1):
            j, t, raw = json.loads(line)
            if progress == 1:
                stage += 1
                progress = 0.0
            require(
                j == stage < len(STAGES) and progress < t <= 1, "unexpected coordinate"
            )
            values = np.asarray(raw)
            require(
                values.shape == (POINTS,)
                and values.dtype.kind in "fiu"
                and np.isfinite(values).all()
                and np.all(values >= last),
                "invalid cumulative work",
            )
            last = values
            progress = t
            if float(t * GRID).is_integer():
                require(j * GRID + int(t * GRID) == len(rows) + 1, "missing sample")
                rows.append(values)
    require(
        len(rows) == len(STAGES) * GRID and i == meta["accepted"], "incomplete history"
    )
    return np.asarray(rows)


def dot(a, b):
    return math.fsum((a * b).flat)


def decompose(data):
    require(
        data.shape == (3, len(STAGES) * GRID, POINTS)
        and np.isfinite(data).all()
        and np.all(data >= 0)
        and np.all(np.diff(data, axis=1) >= 0),
        "inconsistent history",
    )
    require(STAGES[-1] == "return", "expected terminal return")
    ends = data[:, GRID - 1 :: GRID]
    jumps = np.diff(ends, axis=1, prepend=np.zeros_like(ends[:, :1]))
    total = data[:, -GRID:]
    previous = ends[:, -2:-1]
    local = total - previous
    coarse, fine = np.diff(total, axis=0)
    u, v = np.diff(local, axis=0)
    left, right = np.diff(previous, axis=0)
    require(
        np.array_equal(left + u, coarse) and np.array_equal(right + v, fine),
        "lost stage contribution",
    )
    terms = {
        "entry_entry": GRID * dot(left, right),
        "entry_local": dot(left, v),
        "local_entry": dot(u, right),
        "local_local": dot(u, v),
    }
    product = dot(coarse, fine)
    require(
        math.isclose(math.fsum(terms.values()), product, abs_tol=1e-20, rel_tol=1e-13),
        "term sum",
    )
    by_stage = {}
    for j, name in enumerate(STAGES):
        offsets = local if name == "return" else jumps[:, j : j + 1]
        a, b = np.diff(offsets, axis=0)
        by_stage[name] = {
            "end_cumulative": metric(NAME, *ends[:, j]),
            "end_increment": metric(NAME, *jumps[:, j]),
            "coarse_projection": dot(a, fine),
            "fine_projection": dot(b, coarse),
        }
    for key in ("coarse_projection", "fine_projection"):
        require(
            math.isclose(
                math.fsum(r[key] for r in by_stage.values()),
                product,
                abs_tol=1e-20,
                rel_tol=1e-13,
            ),
            "stage sum",
        )
    return {
        "cumulative": metric(NAME, *total),
        "entry": metric(NAME, *previous),
        "within_return": metric(NAME, *local),
        "dot": product,
        "terms": terms,
        "by_stage": by_stage,
        "by_point": [dot(a, b) for a, b in zip(coarse.T, fine.T, strict=True)],
    }


def measure(base):
    source = read(HERE / "current.json")["routes"]["original"]
    advanced = read(HERE / "reference-volume.json")
    require(
        source["fields"][NAME] == advanced["fields"][NAME], "changed dissipation score"
    )
    hashes = {}
    grids = []
    for n in LEVELS:
        ref = source["levels"][str(n)]
        hashes[n] = ref["dissipation_sha256"]
        require(
            hashes[n] == advanced["levels"][str(n)]["dissipation_sha256"],
            "different recorded histories",
        )
        grids.append(
            grid(level_dir(base, "original", n, True) / "dissipation.jsonl", ref)
        )
    result = decompose(np.stack(grids))
    original = source["fields"][NAME]["by_stage"]["return"]
    require(
        {"points": GRID, **result["cumulative"]} == original,
        "different cumulative metric",
    )
    return {"sha256": hashes, **result}


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("base", type=Path)
    cli.add_argument("output", type=Path)
    args = cli.parse_args()
    save(args.output, measure(args.base))
