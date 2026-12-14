"""Reconcile work spent reaching full gravity with the verified half-slab path."""

import argparse
import hashlib
import json
import math
import re
from pathlib import Path

from audit_level import HERE, sha
from audit_managed import require
from half_cost import tally
from secant_path import read

END = HERE / "fine-half-end.json"
OUT = HERE / "fine-cost.json"
STAGES = ("geostatic_equilibration", "retain_full_gravity_state")


def attempt(block, start, *, full=False):
    goal = block[0]["progress"]
    stage = block[0]["stage_index"]
    hold = stage == 1
    last = block[-1]
    require(
        0 <= start < goal <= 1 if not hold else start == goal == 1,
        "unexpected increment",
    )
    require(
        block[0]["kind"] == "attempt_started"
        and last["kind"] in ("accepted", "rejected")
        and all(
            x["stage_index"] == stage
            and x["progress"] == goal
            and (x["linear_solve"] is None) == (x["kind"] != "linear_solved")
            for x in block
        ),
        "mixed attempt",
    )
    steps = block[1:-1:2]
    solves = block[2:-1:2]
    for i, s in enumerate(steps):
        require(
            s["kind"] == "newton"
            and s["newton_iteration"] == i <= 35
            and math.isfinite(s["relative_force_residual"])
            and s["relative_force_residual"] >= 0
            and s["maximum_material_partitions"] >= 1,
            "wrong Newton history",
        )
    for i, s in enumerate(solves):
        x = s["linear_solve"]
        require(
            s["kind"] == "linear_solved"
            and s["newton_iteration"] == i < 35
            and x["method"] == "csr_gmres_ilu0"
            and x["dimension"] == (32200 if full else 19320)
            and x["stored_nonzeros"] == (1580516 if full else 861944)
            and 0 < x["iterations"] <= 3000
            and 0 <= x["true_relative_residual"] <= 1e-10
            and math.isfinite(x["elapsed_seconds"])
            and x["elapsed_seconds"] >= 0,
            "wrong linear solve",
        )
    n = len(solves)
    require(steps and (not hold or n == 0), "missing steps or extra hold work")
    residual = steps[-1]["relative_force_residual"]
    failure = {}
    if last["kind"] == "accepted":
        require(
            last["reason"] == "converged_material_force"
            and last["newton_iteration"] == n == len(steps) - 1
            and last["relative_force_residual"] == residual <= 1e-8,
            "unverified acceptance",
        )
        reason = "accepted"
    else:
        require(not hold and residual > 1e-8, "invalid rejection")
        why = last["reason"]
        if full and why.startswith("GMRES iteration limit"):
            # The solver reports a rejected correction instead of linear_solved.
            # Its residual must never enter the successful-solve statistics.
            limit = re.fullmatch(
                r"GMRES iteration limit 3000; true residual=([0-9]+(?:\.[0-9]+)?e[+-]?[0-9]+)",
                why,
            )
            require(
                limit is not None
                and n < 35
                and len(steps) == n + 1
                and last["newton_iteration"] is None
                and last["relative_force_residual"] is None,
                "incorrect GMRES limit record",
            )
            value = float(limit.group(1))
            require(
                math.isfinite(value) and value > 1e-10,
                "incorrect GMRES rejection residual",
            )
            reason = "gmres_limit"
            failure["failed_linear_solve"] = {
                "newton_iteration": n,
                "iterations": 3000,
                "true_relative_residual": value,
                "elapsed_seconds": None,
            }
        elif "Newton iteration limit" in why:
            require(n == 35 and len(steps) == 36, "incomplete Newton limit")
            reason = "newton_limit"
        else:
            # The last correction is factored and solved, then rejected by
            # the line search. There is no corresponding next Newton point.
            require(
                "global line search failed" in why
                and f"iteration={n - 1}," in why
                and n == len(steps),
                "unrecorded rejection work",
            )
            reason = "line_search"
    return {
        "start": start,
        "target": goal,
        "outcome": reason,
        "last_relative_force": residual,
        "max_partitions": max(x["maximum_material_partitions"] for x in steps),
        **tally(solves),
        **failure,
    }, solves


def trace(raw, audit):
    front = audit["front"]
    source = front["source"]
    digest = hashlib.sha256(raw).hexdigest()
    require(
        source["generation"] == "final"
        and source["progress_sha256"] == digest
        and front["progress"] == 1
        and front["measured"]["force_passed"]
        and audit["front_verification"] is not None,
        "different terminal record",
    )
    start = 0
    rows, block, ok, rejected = [], [], [], []
    hold = None
    for i, line in enumerate(raw.splitlines(), 1):
        rec = json.loads(line)
        step = rec["progress"]
        stage = step["stage_index"]
        require(
            rec["sequence"] == i
            and rec["job_id"] == audit["job_id"]
            and rec["schema"] == "soil-fem-stages-job-progress/1"
            and step["schema"] == "soil-fem-stage-progress/1"
            and stage in (0, 1)
            and step["stage"] == STAGES[stage]
            and hold is None,
            "wrong source or sequence",
        )
        block.append(step)
        if step["kind"] not in ("accepted", "rejected"):
            continue
        row, solves = attempt(block, start)
        block = []
        if stage:
            hold = row
            continue
        rows.append(row)
        if row["outcome"] == "accepted":
            ok.extend(solves)
            start = row["target"]
        else:
            rejected.extend(solves)
    require(
        not block
        and hold is not None
        and [r["target"] for r in rows if r["outcome"] == "accepted"]
        == front["accepted"]
        and [[r["start"], r["target"]] for r in rows if r["outcome"] != "accepted"]
        == front["rejected"]
        and len(ok) == front["accepted_newton"]
        and tally(ok)["iterations"] == front["accepted_gmres"],
        "different committed history",
    )
    return {
        "job_id": audit["job_id"],
        "progress_sha256": digest,
        "accepted": tally(ok),
        "rejected": tally(rejected),
        "total": tally(ok + rejected),
        "after_checkpoint_8": tally(
            [s for s in ok + rejected if s["progress"] > 0.9921875]
        ),
        "max_linear_residual": max(
            s["linear_solve"]["true_relative_residual"] for s in ok + rejected
        ),
        "gravity": rows,
        "hold": hold,
    }


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("folder", type=Path)
    cli.add_argument("--check", action="store_true")
    args = cli.parse_args()
    report = trace((args.folder / "progress.jsonl").read_bytes(), read(END))
    report["audit_sha256"] = sha(END)
    if args.check:
        require(report == read(OUT), "different fine work report")
    else:
        with OUT.open("x", encoding="utf8", newline="\n") as f:
            print(json.dumps(report, indent=2, allow_nan=False), file=f)
    print({k: v for k, v in report.items() if k not in ("gravity", "hold")})
