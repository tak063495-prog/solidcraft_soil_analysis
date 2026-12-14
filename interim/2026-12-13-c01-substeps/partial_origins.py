"""Track how earlier partial-opening work increments affect later level gaps."""

import argparse
import json
import math
from pathlib import Path

import numpy as np
from boundary_reaction import dyadic
from matched_audit import PARTIAL_SHA
from matched_audit import audit as double_audit
from opening_pair import audit as weight_audit
from work_origins import (
    FIELD,
    GRID,
    HERE,
    LEVELS,
    PAIRS,
    POINTS,
    STAGES,
    allocate,
    read,
    require,
    sha,
)
from work_split import KEYS, breakdown

OPEN = STAGES.index("open")
CLOSE = STAGES.index("recontact")
PHASES = STAGES[OPEN:]
CONTROL_SHA = "5427031c5a677204d84e78c7ab5ef7fe95fd7e94d7fe0a5e6e950087bc6b5e38"


def carry(work, unit, width):
    """Rows are observation stages, columns are origins, including their signs."""
    require(
        work.ndim == 4
        and work.shape[:2] == (2, 2)
        and work.dtype == object
        and width > 0
        and work.shape[2] > 1
        and (work.shape[2] - 1) % width == 0
        and np.array_equal(work[0, :, 0], work[1, :, 0]),
        "invalid carry history",
    )
    gap = work[:, 0] - work[:, 1]
    change = gap[1] - gap[0]
    weight = gap[1] + gap[0]
    rows = []
    scale = unit**2
    total = 0
    for start in range(0, len(change) - 1, width):
        span = slice(start + 1, start + width + 1)
        earlier = np.diff(change[: start + 1 : width], axis=0) @ weight[span].sum(
            axis=0
        )
        now = ((change[span] - change[start]) * weight[span]).sum()
        before, after = (np.square(g[span]).sum() for g in gap)
        require(sum(earlier) + now == after - before, "unbalanced stage")
        rows.append(
            {
                "before": math.sqrt(before / scale),
                "after": math.sqrt(after / scale),
                "change": (after - before) / scale,
                "sources": [v / scale for v in [*earlier, now]],
            }
        )
        total += after - before
    require(
        total == np.square(gap[1, 1:]).sum() - np.square(gap[0, 1:]).sum(),
        "unbalanced path",
    )
    return rows


def closed_points(status):
    """Classify by the open endpoint only. Record closure independently in each run."""
    require(
        status.shape == (2, len(LEVELS), 2 * GRID + 1, POINTS)
        and np.isin(status, [0, 1, 2]).all(),
        "invalid contact field",
    )
    opened = status[:, :, GRID] == 0
    mask = opened[0, 0]
    require(
        0 < mask.sum() < POINTS and (opened == mask).all(), "different opening sets"
    )
    closed = (status[:, :, GRID + 1 :] != 0).all(axis=-1)
    require(closed.any(axis=-1).all(), "incomplete closure")
    return np.flatnonzero(mask).tolist(), (closed.argmax(axis=-1) + 1).tolist()


def summarize(work, unit, slip, reports, pair):
    stages = carry(work, unit, GRID)
    for row, stage in zip(stages, PHASES, strict=True):
        for name, report in zip(("before", "after"), reports, strict=True):
            target = report["fields"][FIELD]["by_stage"][stage][pair + "_norm"]
            require(
                math.isclose(row[name], target, rel_tol=1e-12), "stage norm differs"
            )
    # Observe recontact only, but include changes to work produced before it.
    w = work[:, :, : 2 * GRID + 1]
    d = slip[:, :, : 2 * GRID + 1]
    state, intervals = allocate(w, unit, skip=GRID)
    parts = breakdown(w, unit, d, skip=GRID)
    row = stages[CLOSE - OPEN]
    require(
        state["squared_change"] == parts["squared_change"] == row["change"],
        "wrong window",
    )
    by_time = np.zeros((2 * GRID, len(KEYS)))
    unpaired = 0
    for item in parts["intervals"]:
        by_time[item["end"] - 1] += item["terms"]
        unpaired += item["unpaired"]
    for j, expected in enumerate(row["sources"]):
        values = [t[2] for t in intervals[j * GRID : (j + 1) * GRID]]
        require(
            math.isclose(math.fsum(values), expected, rel_tol=1e-12, abs_tol=1e-28),
            "origin mismatch",
        )
    return {
        "stages": stages,
        "recontact": {
            "point_terms": parts["points"],
            "terms": parts["terms"],
            "unpaired": unpaired,
            "largest_point": state["largest_point"],
            "largest_origin": state["largest_origin"],
            "largest_observation": state["largest_observation"],
            "numerators": state["numerators"],
            "denominator_power": state["denominator_power"],
            "intervals": [
                r + t for r, t in zip(intervals, by_time.tolist(), strict=True)
            ],
        },
    }


def accepted_coordinates(path, level):
    """Use accepted endpoints only. Keep the exact coordinates until comparison."""
    require(sha(path) == level["receipt"]["dissipation.jsonl"], "wrong accepted record")
    bins = [[] for _ in range(2 * GRID)]
    with path.open("rb") as source:
        for line in source:
            stage, time, _ = json.loads(line)
            if OPEN <= stage <= CLOSE:
                index = (stage - OPEN) * GRID + math.ceil(time * GRID) - 1
                bins[index].append(time)
    for i, times in enumerate(bins):
        require(times and times[-1] == (i % GRID + 1) / GRID, "missing grid boundary")
    return bins


def accepted_changes(folders, reports, n):
    a, b = [
        accepted_coordinates(
            folder / str(n) / "dissipation.jsonl", report["levels"][str(n)]
        )
        for folder, report in zip(folders, reports, strict=True)
    ]
    return [[len(x), len(y), x != y] for x, y in zip(a, b, strict=True)]


def study(original, candidate, *, double=False):
    path = HERE / "partial-12.json"
    require(sha(path) == PARTIAL_SHA and CLOSE == OPEN + 1, "wrong partial study")
    histories = {}
    if double:
        record = double_audit(
            original, candidate, partial_double=True, histories=histories
        )
        reports = [read(path), record["partial_double"]]
    else:
        record = weight_audit(
            original, candidate, path, partial=True, histories=histories
        )
        saved = HERE / "partial-pair.json"
        require(sha(saved) == CONTROL_SHA and read(saved) == record, "wrong control")
        reports = [record["control"], read(path)]
    require(all("verdict" in r for r in reports), "need two complete triplets")

    def grid(field, end=None):
        return np.stack(
            [
                [
                    histories[n][i].grid(field, GRID)[OPEN * GRID - 1 : end]
                    for n in LEVELS
                ]
                for i in range(2)
            ]
        )

    opened, first = closed_points(grid("contact_status", (CLOSE + 1) * GRID))
    work, unit = dyadic(grid(FIELD))
    slip, _ = dyadic(grid("accumulated", (CLOSE + 1) * GRID))
    require(
        work.shape == (2, 3, len(PHASES) * GRID + 1, POINTS)
        and slip.shape == work[:, :, : 2 * GRID + 1].shape
        and (work >= 0).all()
        and (np.diff(work, axis=2) >= 0).all(),
        "wrong histories",
    )
    pairs = {}
    for i, key in enumerate(PAIRS):
        pairs[key] = summarize(
            work[:, i : i + 2], unit, slip[:, i : i + 2], reports, key
        )
    return {
        "comparison": "partial_double" if double else "weight_closed_slip",
        "weighted_sha256": PARTIAL_SHA,
        "input_sha256": [
            [r["levels"][str(n)]["receipt"]["input.json"] for n in LEVELS]
            for r in reports
        ],
        "grid": GRID,
        "levels": list(LEVELS),
        "stages": list(PHASES),
        "opened": opened,
        "first_closed": first,
        "accepted": {
            str(n): accepted_changes((original, candidate), reports, n) for n in LEVELS
        },
        "parts": list(KEYS),
        "interval_columns": ["coarser", "finer", "origin", "observed", *KEYS],
        "pairs": pairs,
    }


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    for name in ("original", "candidate", "output"):
        cli.add_argument(name, type=Path)
    cli.add_argument("--partial-double", action="store_true")
    cli.add_argument("--check", action="store_true")
    args = cli.parse_args()
    data = study(args.original, args.candidate, double=args.partial_double)
    raw = (json.dumps(data, allow_nan=False, separators=(",", ":")) + "\n").encode()
    if args.check:
        require(args.output.read_bytes() == raw, "changed partial origins")
    else:
        with args.output.open("xb") as f:
            f.write(raw)
    for name, item in data["pairs"].items():
        print(name, item["stages"][1], item["recontact"]["largest_origin"])
