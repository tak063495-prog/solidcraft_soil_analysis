"""Compare nonlinear iterations only while the two gravity paths agree."""

import argparse
import json
from pathlib import Path

from audit_level import sha
from audit_managed import require
from fine_cost import END, OUT
from fine_cost import trace as half_trace
from full_cost import trace as full_trace
from secant_path import read


def residuals(raw, rows):
    """Extract Newton values from the verified prefix, excluding the hold."""
    result, block = [], []
    for line in raw.splitlines():
        if len(result) == len(rows):
            break
        event = json.loads(line)["progress"]
        if event["kind"] == "newton":
            block.append(event["relative_force_residual"])
        elif event["kind"] in ("accepted", "rejected"):
            row = rows[len(result)]
            require(
                len(block) == row["solves"] + (row["outcome"] != "line_search")
                and block[-1] == row["last_relative_force"],
                "wrong Newton sequence",
            )
            result.append(block)
            block = []
    require(len(result) == len(rows), "incomplete Newton sequence")
    return result


def step(row):
    return row["start"], row["target"], row["outcome"] == "accepted"


def compare(full, half, full_forces, half_forces):
    require(
        len(full) == len(full_forces) and len(half) == len(half_forces),
        "missing force records",
    )
    differences = []
    n = 0
    keys = ("outcome", "solves", "max_partitions")
    for i, (a, b) in enumerate(zip(full, half)):
        if step(a) != step(b):
            break
        n += 1
        if all(a[k] == b[k] for k in keys):
            continue
        # A line search may reject a correction without another Newton observation.
        j = min(len(full_forces[i]), len(half_forces[i])) - 1
        require(j >= 0, "empty force sequence")
        differences.append(
            {
                "attempt": n,
                "start": a["start"],
                "target": a["target"],
                "full": {k: a[k] for k in keys},
                "half": {k: b[k] for k in keys},
                "last_shared_iteration": j,
                "full_force_ratio": full_forces[i][j],
                "half_force_ratio": half_forces[i][j],
            }
        )
    branch = None
    if n < len(full):
        branch = {
            "attempt": n + 1,
            "full": list(step(full[n])),
            "half": list(step(half[n])) if n < len(half) else None,
        }
    return {
        "matched_attempts": n,
        "matched_accepted": sum(step(r)[2] for r in full[:n]),
        "first_different_step": branch,
        "iteration_differences": differences,
    }


def analyze(job, half, audit):
    full_raw = (job / "progress.jsonl").read_bytes()
    half_raw = (half / "progress.jsonl").read_bytes()
    a = full_trace(full_raw, read(audit))
    b = half_trace(half_raw, read(END))
    cost = audit.with_suffix(".cost.json")
    require(
        {**a, "audit_sha256": sha(audit)} == read(cost)
        and {**b, "audit_sha256": sha(END)} == read(OUT),
        "different cost records",
    )
    rows, other = a["gravity"], b["gravity"]
    return {
        "full_cost_sha256": sha(cost),
        "half_cost_sha256": sha(OUT),
        "gravity_force_limit": 1e-8,
        **compare(rows, other, residuals(full_raw, rows), residuals(half_raw, other)),
    }


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("job", type=Path)
    cli.add_argument("half", type=Path)
    cli.add_argument("audit", type=Path)
    cli.add_argument("--check", action="store_true")
    args = cli.parse_args()
    report = analyze(args.job, args.half, args.audit)
    path = args.audit.with_suffix(".steps.json")
    if args.check:
        require(read(path) == report, "different iteration comparison")
    else:
        with path.open("x", encoding="utf8", newline="\n") as f:
            print(json.dumps(report, indent=2, allow_nan=False), file=f)
    print(
        report["matched_attempts"],
        len(report["iteration_differences"]),
        report["first_different_step"],
    )
