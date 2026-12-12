"""Quantify the alternate path's one-ULP reload endpoint change at three levels."""

import argparse
import hashlib
import json
from pathlib import Path

import numpy as np

from uniform import (
    LEVELS,
    STAGES as SOURCE,
    binary,
    read,
    require,
    save,
    sha,
    path_case,
)
from assess import GRID, CATEGORIES, History, audit, score


def inventory(root):
    names = [p for folder in ("src", "examples") for p in (root / folder).rglob("*.rs")]
    names += [root / k for k in ("Cargo.toml", "Cargo.lock", "rust-toolchain.toml")]
    return {p.relative_to(root).as_posix(): sha(p) for p in names}


def check_sources(old, new):
    a, b = inventory(old), inventory(new)
    require(
        a.keys() == b.keys() and {k for k in a if a[k] != b[k]} == {SOURCE},
        "uncontrolled source differences",
    )
    del a[SOURCE]
    return hashlib.sha256(json.dumps(a, sort_keys=True).encode()).hexdigest()


def schedule(folder):
    with (folder / "trace.jsonl").open("rb") as stream:
        return [
            (t["stage"], t["from"], t["to"], t["accepted"], t["reason"])
            for t in map(json.loads, stream)
        ]


def compare_schedule(left, right):
    """Report coordinate drift only when the solver decisions still correspond."""

    def decisions(steps):
        return [(stage, ok, why) for stage, _, _, ok, why in steps]

    if decisions(left) != decisions(right):
        return {"same_decisions": False}
    changed = [i for i, (x, y) in enumerate(zip(left, right, strict=True)) if x != y]
    return dict(
        same_decisions=True,
        changed_intervals=len(changed),
        changed_stages=sorted({left[i][0] for i in changed}),
        max_coordinate_change=max(
            (abs(left[i][k] - right[i][k]) for i in changed for k in (1, 2)),
            default=0.0,
        ),
    )


def aligned(left, right):
    require(left.count == right.count == 7 * GRID, "incomplete alternate comparison")
    start = 6 * GRID - 1
    rows = {}
    for field in left.meta["fields"]:
        a, b = [h.grid(field, GRID) for h in (left, right)]
        require(
            np.array_equal(a[:start], b[:start]), "pre-endpoint field changed: " + field
        )
        diff = np.asarray(a[start:], float) - np.asarray(b[start:], float)
        metrics = {"changed_components": int(np.count_nonzero(diff))}
        if field not in CATEGORIES:
            metrics.update(
                peak_at_reload_endpoint=float(np.max(np.abs(diff[0]))),
                peak_in_return=float(np.max(np.abs(diff[1:]))),
                peak_at_return_endpoint=float(np.max(np.abs(diff[-1]))),
            )
        rows[field] = metrics
    return rows


def measure(old, new, previous):
    baseline = read(previous)
    require(
        baseline["build"] == read(old / "build.json")
        and sha(binary(old)) == baseline["build"]["driver_sha256"],
        "wrong baseline",
    )
    updated = read(new / "build.json")
    require(sha(binary(new)) == updated["driver_sha256"], "wrong candidate")
    same = check_sources(old, new)
    series = []
    levels = {}
    for n in LEVELS:
        name = "alternate" + str(n)
        earlier = baseline["routes"]["alternate"]["levels"][str(n)]
        require(
            earlier["complete"]
            and sha(old / name / "trace.jsonl") == earlier["trace_sha256"],
            "missing baseline path",
        )
        left = History(old / name / "fields", "native", GRID, earlier["stages"])
        require(left.meta == earlier["fields"], "wrong field history")
        case = path_case("alternate", n)
        start, end = [s["target_factor"] for s in case["stages"][3:5]]
        require(
            start == -0.075 and end == 0.060 and start + (end - start) != end,
            "not a rounded reversal",
        )
        after, right = audit(new, "alternate", n)
        diff = aligned(left, right)
        a, b = map(schedule, [old / name, new / name])
        first = next(
            (i for i, (x, y) in enumerate(zip(a, b)) if x != y), min(len(a), len(b))
        )
        prefix = next(
            i for i, x in enumerate(a) if x[:1] == ("reload",) and x[2] == 1.0
        )
        require(first >= prefix, "unexpected earlier proposal change")
        series.append(right)
        levels[str(n)] = dict(
            candidate=after,
            matching_initial_trials=first,
            same_schedule=a == b,
            schedule_comparison=compare_schedule(a, b),
            first_unmatched_previous=a[first] if first < len(a) else None,
            first_unmatched_candidate=b[first] if first < len(b) else None,
            differences=diff,
        )
        print(n, "identical schedule", a == b, diff["plastic_slip"], flush=True)
    return dict(
        common_sources_sha256=same,
        previous_report_sha256=sha(previous),
        build=updated,
        levels=levels,
        **score(series),
    )


if __name__ == "__main__":
    require(__debug__, "enable assertions")
    cli = argparse.ArgumentParser(description=__doc__)
    for key in ("old", "new", "baseline", "output"):
        cli.add_argument(key, type=Path)
    args = cli.parse_args()
    save(args.output, measure(args.old, args.new, args.baseline))
