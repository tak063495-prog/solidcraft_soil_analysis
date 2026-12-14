"""Account for every recorded linear solve, including rejected geostatic trials."""

import argparse
import hashlib
import json
import math
from pathlib import Path

from audit_level import HERE
from audit_managed import require
from secant_path import read

OUT = HERE / "half-cost.json"


def tally(lines):
    rows = [s["linear_solve"] for s in lines]
    return {
        "solves": len(rows),
        "iterations": sum(x["iterations"] for x in rows),
        "seconds": math.fsum(x["elapsed_seconds"] for x in rows),
    }


def measure(data, folder):
    raw = (folder / "progress.jsonl").read_bytes()
    last = data["frames"][-1]
    digest = hashlib.sha256(raw).hexdigest()
    require(
        digest == last["source"]["progress_sha256"]
        and last["source"]["generation"] == "final",
        "unexpected work ledger",
    )
    current = None
    accepted = []
    cutbacks = []
    solves = []
    costs = []
    progress = 0.0
    for n, line in enumerate(raw.splitlines(), 1):
        r = json.loads(line)
        require(
            r["sequence"] == n and r["job_id"] == data["job_id"], "changed provenance"
        )
        step = r["progress"]
        if step["stage_index"] != 0:
            require(
                progress == 1 and step["linear_solve"] is None, "unexpected hold work"
            )
            continue
        kind = step["kind"]
        if kind == "attempt_started":
            require(
                current is None and progress < step["progress"] <= 1,
                "unexpected attempt",
            )
            current = step["progress"]
            solves = []
        require(current == step["progress"], "mismatched load")
        if kind == "linear_solved":
            item = step["linear_solve"]
            require(
                math.isfinite(item["elapsed_seconds"])
                and item["elapsed_seconds"] >= 0
                and 0 <= item["true_relative_residual"] <= 1e-10
                and item["method"] == "csr_gmres_ilu0",
                "nonconforming linear solution",
            )
            solves.append(step)
            costs.append(
                (
                    item["dimension"],
                    item["matrix_storage_bytes"],
                    item["workspace_storage_bytes"],
                )
            )
        elif kind in ("accepted", "rejected"):
            if kind == "accepted":
                progress = current
                accepted.append((progress, solves))
            else:
                require(
                    "Newton iteration limit" in step["reason"],
                    "unmeasured linear failure",
                )
                cutbacks.append(([progress, current], solves))
            current = None
        else:
            require(kind in ("attempt_started", "newton"), "unexpected event")
    require(
        current is None
        and [p for p, _ in accepted] == last["accepted"]
        and [p for p, _ in cutbacks] == last["rejected"]
        and len(set(costs)) == 1,
        "inconsistent work",
    )
    ok = [r for _, rows in accepted for r in rows]
    rejected = [r for _, rows in cutbacks for r in rows]
    require(
        tally(ok)["iterations"] == last["accepted_gmres"]
        and len(ok) == last["accepted_newton"],
        "different accepted counts",
    )
    early = [r for r in ok + rejected if r["progress"] <= 0.75]
    return {
        "job_id": data["job_id"],
        "progress_sha256": digest,
        "dimension": costs[0][0],
        "matrix_bytes": costs[0][1],
        "workspace_bytes": costs[0][2],
        "through_75_percent": tally(early),
        "accepted": tally(ok),
        "rejected": tally(rejected),
        "total": tally(ok + rejected),
    }


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    for k in ("half", "paired"):
        cli.add_argument(k, type=Path)
    cli.add_argument("--check", action="store_true")
    args = cli.parse_args()
    report = read(HERE / "half-hold.json")
    output = {k: measure(report[k], getattr(args, k)) for k in ("half", "paired")}
    if args.check:
        require(read(OUT) == output, "different computational cost")
    else:
        with OUT.open("x", encoding="utf8", newline="\n") as f:
            print(json.dumps(output, indent=2, allow_nan=False), file=f)
    for k in output:
        print(k, output[k]["total"])
