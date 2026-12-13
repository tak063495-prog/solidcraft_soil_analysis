"""Validate the two shortened load traces; neither may update the parent state."""

import argparse
import json
from pathlib import Path

from compare import canonical, events, load, require
from force_gravity import PARENT, TARGET
from force_lab import PROJECTION, check
from force_report import inspect
from recheck_audit import write


def summarize(trace, responses, fraction):
    target = PARENT + fraction * (TARGET - PARENT)
    detail = trace[-3]
    require(
        detail["progress"] == target
        and detail["reason"] in {"no_decrease", "linear_limit"},
        "changed outcome",
    )
    (initial,) = (r for r in trace if r["kind"] == "parent")
    require(initial["force"] <= 1e-8, "wrong parent")
    iterations = []
    current = None
    after = None
    maximum = 0.0
    for r in trace:
        if r["kind"] == "iterate":
            require(
                r["progress"] == target
                and r["force"] > 1e-8
                and r["k"] == len(iterations)
                and (current is None or r["force"] == after)
                and r["original_force"] == responses[r["id"]]["force"]
                and responses[r["id"]]["tangent"],
                "inconsistent iterate",
            )
            current = r["force"]
            after = None
            iterations.append({"force": current, "lines": 0, "alpha": None})
        if r["kind"] == "direct":
            stats = r["checks"][-1]
            if not r["usable"]:
                require(
                    r == trace[-4]
                    and len(r["checks"]) == 3
                    and r["k"] == len(iterations) - 1
                    and "linear" not in iterations[-1]
                    and all(
                        t["double_ratio"] > 1e-10
                        or (not t["within_1e-10"] and t["lower_1e-18"] >= 100000000)
                        for t in r["checks"]
                    ),
                    "unexplained rejection",
                )
                iterations[-1]["rejected"] = stats
                continue
            require(
                r["k"] == len(iterations) - 1
                and r["usable"]
                and stats["within_1e-10"]
                and 0 <= stats["lower_1e-18"] <= stats["upper_1e-18"] <= 100000000
                and 0 <= stats["double_ratio"] <= 1e-10
                and 1 <= len(r["checks"]) <= 3
                and "linear" not in iterations[-1],
                "unverified linear solve",
            )
            maximum = max(maximum, stats["double_ratio"])
            iterations[-1]["linear"] = stats["double_ratio"]
        if r["kind"] == "line":
            step = iterations[-1]
            f = r["force"]
            require(
                "linear" in step
                and after is None
                and r["k"] == len(iterations) - 1
                and r["alpha"] == 2.0 ** (-step["lines"])
                and (f is None) == (responses[r["id"]]["shortage"] > 0)
                and r["take"]
                == (f is not None and f < current * (1 - 1e-4 * r["alpha"])),
                "invalid line search",
            )
            step["lines"] += 1
            if r["take"]:
                step["alpha"] = r["alpha"]
                after = f
    require(
        after is None
        and len(iterations) <= 35
        and (
            (detail["reason"] == "no_decrease" and iterations[-1]["lines"] == 12)
            or (
                detail["reason"] == "linear_limit"
                and "rejected" in iterations[-1]
                and iterations[-1]["lines"] == 0
            )
        ),
        "missing final search",
    )
    return {
        "target": target,
        "parent_force": initial["force"],
        "iterations": iterations,
        "maximum_linear": maximum,
        "reason": detail["reason"],
    }


def audit(folder, half, quarter, output, verify):
    build = check(folder)
    reference = load(PROJECTION / "summary.json")
    report = {}
    for label, path, fraction in (("half", half, 0.5), ("quarter", quarter, 0.25)):
        trace = events(path / "fraction.jsonl")
        rows = inspect(trace, reference, build)
        result = summarize(trace, rows, fraction)
        print(label, result["iterations"][-1], result["maximum_linear"])
        report[label] = result
        write(
            output / (label + ".jsonl.gz"),
            b"".join(canonical(r) + b"\n" for r in trace),
            verify,
        )
    write(
        output / "fractions.json",
        (json.dumps(report, indent=2, allow_nan=False) + "\n").encode(),
        verify,
    )


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    keys = ("folder", "half", "quarter", "output")
    for key in keys:
        cli.add_argument(key, type=Path)
    cli.add_argument("--check", action="store_true")
    args = cli.parse_args()
    audit(*(getattr(args, k).resolve() for k in keys), args.check)
