"""Check prediction was enabled after one unchanged increment, then compare the fields."""

import argparse
from functools import partial
from pathlib import Path

from combined import ORIGINS, controls, manifest, references, validate
from compare import load, require
from secant_audit import audit, compare_span
from secant_audit import live as reference_span
from span_audit import attempts

live = partial(reference_span, refs=references, origins=ORIGINS)


def measure(label, data, build):
    a, b, raw = references(label)
    control, baseline = live(label)
    source, *log, ending = data
    _, case = controls()
    start = ORIGINS[label][1]
    require(
        build["files"] == manifest()
        and source["kind"] == "source"
        and source["mode"] == label
        and source["binary"] == build["binary"]
        and source["result"] == load(a)["checkpoint_sha256"]
        and source["settings"] == case["settings"],
        "different start or solver",
    )
    n = len(next(attempts(control)))
    enabled = {
        "kind": "enabled",
        "progress": start + 1 / 1024,
        "settings": {**case["settings"], "geostatic_secant": True},
    }
    require(
        len(log) > n
        and log[n] == enabled
        and sum(r["kind"] == "enabled" for r in log) == 1,
        "predictor switch changed",
    )
    rows = log[:n] + log[n + 1 :]
    step = 1 / 1024
    current = start
    count = 0
    for i, group in enumerate(attempts(rows)):
        goal = current + step
        require(
            step >= 1 / 4096 and group[0]["progress"] == goal, "wrong trial increment"
        )
        if group[-1]["kind"] == "accepted":
            current = goal
        else:
            step /= 2
        count += int(i > 0)
    return compare_span(
        label, source, rows, ending, count, start, b, raw, control, baseline
    )


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("work", type=Path)
    cli.add_argument("label", choices=ORIGINS)
    cli.add_argument("output", type=Path)
    cli.add_argument("--check", action="store_true")
    args = cli.parse_args()
    audit(
        args.work.resolve(),
        args.label,
        args.output,
        args.check,
        verify=validate,
        analyze=measure,
    )
