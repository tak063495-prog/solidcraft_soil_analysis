"""Reconcile the immutable prefix of the full-width log with one retained checkpoint."""

import argparse
import hashlib
import json
from pathlib import Path

from audit_level import sha
from audit_managed import require
from capture_depth import FULL_MESH
from fine_cost import STAGES, attempt
from half_cost import tally
from secant_path import read


def linear_failures(rows):
    failed = [r["failed_linear_solve"] for r in rows if "failed_linear_solve" in r]
    if not failed:
        return {}
    iterations = sum(f["iterations"] for f in failed)
    return {
        "linear_failures": {
            "count": len(failed),
            "iterations": iterations,
            "max_true_relative_residual": max(
                f["true_relative_residual"] for f in failed
            ),
            "iterations_including_completed": iterations
            + sum(r["iterations"] for r in rows),
            "elapsed_seconds": None,
        }
    }


def trace(raw, audit, *, next_rejection=False):
    state = audit["full"]
    source = state["source"]
    gen = source["generation"]
    terminal = gen in ("stopped", "final")
    require(not (terminal and next_rejection), "no attempt after a terminal state")
    count = len(state["accepted"])
    require(
        audit["independent_full_width_solve"] is True
        and audit["mesh_sha256"] == FULL_MESH
        and state["measured"]["force_passed"]
        and (
            terminal
            or (
                type(gen) is int
                and gen > 0
                and count == 8 * gen
                and source["job_id"] == audit["job_id"]
            )
        ),
        "wrong full-width source",
    )
    if terminal:
        require(
            hashlib.sha256(raw).hexdigest() == source["progress_sha256"],
            "changed terminal log",
        )
    start = 0
    rows, accepted, rejected, block, goals = [], [], [], [], []
    hold = None
    saved = None
    following = None
    prefix = hashlib.sha256()
    for i, line in enumerate(raw.splitlines(keepends=True), 1):
        prefix.update(line)
        record = json.loads(line)
        step = record["progress"]
        stage = step["stage_index"]
        require(
            record["schema"] == "soil-fem-stages-job-progress/1"
            and step["schema"] == "soil-fem-stage-progress/1"
            and record["sequence"] == i
            and record["job_id"] == audit["job_id"]
            and stage in (0, 1)
            and step["stage"] == STAGES[stage]
            and hold is None,
            "incorrect job or sequence",
        )
        block.append(step)
        if step["kind"] not in ("accepted", "rejected"):
            continue
        row, solves = attempt(block, start, full=True)
        if saved is not None:
            require(
                stage == 0 and row["outcome"] != "accepted",
                "next attempt was not rejected",
            )
            following = {
                "generation": gen,
                "job_id": audit["job_id"],
                "checkpoint_prefix_sha256": saved,
                "rejection_prefix_sha256": prefix.hexdigest(),
                "last_sequence": i,
                "rejection": row,
                "completed_linear": tally(solves),
                **linear_failures([row]),
            }
            block = []
            break
        block = []
        if stage:
            hold = row
            continue
        rows.append(row)
        if row["outcome"] == "accepted":
            start = row["target"]
            goals.append(start)
            accepted.extend(solves)
            # Ignore the live tail, including any partially written next event.
            if not terminal and len(goals) == count:
                if not next_rejection:
                    break
                saved = prefix.hexdigest()
        else:
            rejected.extend(solves)
    require(
        not block
        and (hold is not None) == (gen == "final")
        and goals == state["accepted"]
        and start == state["progress"]
        and [[r["start"], r["target"]] for r in rows if r["outcome"] != "accepted"]
        == state["rejected"]
        and len(accepted) == state["accepted_newton"]
        and tally(accepted)["iterations"] == state["accepted_gmres"],
        "different checkpoint history",
    )
    if next_rejection:
        require(following is not None, "missing next rejection")
        return following
    return {
        "job_id": audit["job_id"],
        "generation": gen,
        "progress_prefix_sha256": prefix.hexdigest(),
        "accepted": tally(accepted),
        "rejected": tally(rejected),
        "total": tally(accepted + rejected),
        **linear_failures(rows),
        "max_linear_residual": max(
            s["linear_solve"]["true_relative_residual"] for s in accepted + rejected
        ),
        "gravity": rows,
        "hold": hold,
    }


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("job", type=Path)
    cli.add_argument("audit", type=Path)
    cli.add_argument("--check", action="store_true")
    cli.add_argument("--next-rejection", action="store_true")
    args = cli.parse_args()
    output = args.audit.with_suffix(".cost.json")
    raw = (args.job / "progress.jsonl").read_bytes()
    audit = read(args.audit)
    data = trace(raw, audit)
    data["audit_sha256"] = sha(args.audit)
    if args.next_rejection:
        require(data == read(output), "different preceding checkpoint")
        after = trace(raw, audit, next_rejection=True)
        require(
            after["checkpoint_prefix_sha256"] == data["progress_prefix_sha256"],
            "changed checkpoint prefix",
        )
        data = {**after, "cost_sha256": sha(output)}
        output = args.audit.with_suffix(".rejection.json")
    if args.check:
        require(data == read(output), "different cost report")
    else:
        with output.open("x", encoding="utf8", newline="\n") as stream:
            print(json.dumps(data, indent=2, allow_nan=False), file=stream)
    if args.next_rejection:
        print(data["generation"], data["rejection"])
    else:
        print(
            data["generation"],
            data["total"],
            data["max_linear_residual"],
            data.get("linear_failures", {}),
        )
