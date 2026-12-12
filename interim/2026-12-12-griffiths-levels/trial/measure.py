"""Validate all progress events of an xy2 held-out trial, including rejected Newton paths."""

import argparse
import itertools
import json
import math
import re
from pathlib import Path

from replay import HERE, MODES, sha


def require(ok, message):
    if not ok:
        raise ValueError(message)


def digest(s):
    return isinstance(s, str) and re.fullmatch("[0-9a-f]{64}", s) is not None


def validate(events, reference, mode):
    source, start, *body, end, result = events
    expected = reference["attempts"][-1]
    target = expected["progress_to"]
    settings = reference["settings"] | {
        "tangent_perturbation": {"h7": 1e-7, "h8": 1e-8, "h9": 1e-9}[mode]
    }
    require(
        source["kind"] == "source"
        and source["mode"] == mode
        and source["result"] == reference["files_sha256"]["result.json"]
        and digest(source["parent"])
        and digest(source["binary"])
        and source["settings"] == settings,
        "unexpected parent or settings",
    )
    require(
        all(source["held_out"][k] == v for k, v in expected.items()),
        "held-out trial mismatch",
    )
    require(
        start["kind"] == "attempt_started" and result["kind"] == "outcome",
        "expected one complete trial",
    )
    for event in events[1:-1]:
        require(
            event["schema"] == "soil-fem-stage-progress/1"
            and event["stage_index"] == 0
            and event["stage"] == expected["stage"]
            and event["progress"] == target,
            "wrong progress",
        )
    require(len(body) % 2 == 1, "missing terminal Newton residual")
    force = []
    linear = []
    for i, row in enumerate(body):
        require(row["newton_iteration"] == i // 2, "out of order iterations")
        if i % 2 == 0:
            value = row["relative_force_residual"]
            require(
                row["kind"] == "newton"
                and value >= 0
                and math.isfinite(value)
                and row["maximum_material_partitions"] >= 1,
                "invalid force evaluation",
            )
            force.append(value)
        else:
            info = row["linear_solve"]
            require(
                row["kind"] == "linear_solved"
                and row["reason"] is None
                and info["method"] == "csr_gmres_ilu0"
                and 0 < info["iterations"] <= 3000
                and 0
                <= info["true_relative_residual"]
                <= settings["relative_linear_tolerance"],
                "invalid linear solve",
            )
            linear.append(info)
    k = len(linear)
    require(
        k > 0
        and k <= settings["maximum_newton_iterations"]
        and len({(s["dimension"], s["stored_nonzeros"]) for s in linear}) == 1,
        "linear system changed",
    )
    limit = settings["relative_force_tolerance"]
    require(min(force[:-1]) > limit, "continued after force acceptance")
    require(
        result["accepted"] is (force[-1] <= limit)
        and result["reason"] == end["reason"]
        and digest(result["state"]),
        "outcome mismatch",
    )
    if result["accepted"]:
        require(
            end["kind"] == "accepted"
            and result["progress"] == target
            and result["newton"] == end["newton_iteration"] == k
            and result["force"] == end["relative_force_residual"] == force[-1]
            and result["state"] != source["parent"]
            and result["reason"] == "converged_material_force",
            "unverified acceptance",
        )
    else:
        prefix = (
            "numerical solve failed: Newton iteration limit; material force residual="
        )
        require(
            end["kind"] == "rejected"
            and result["progress"] == expected["progress_from"]
            and k == settings["maximum_newton_iterations"]
            and result["reason"].startswith(prefix)
            and float(result["reason"][len(prefix) :]) == force[-1]
            and result["state"] == source["parent"]
            and result["newton"] is None
            and result["force"] is None,
            "unverified rejection",
        )
    if mode == "h7":
        require(
            result["reason"] == expected["reason"] and result["accepted"] is False,
            "original not reproduced",
        )
    return {
        "tangent_perturbation": settings["tangent_perturbation"],
        "accepted": result["accepted"],
        "first_force": force[0],
        "minimum_force": min(force),
        "minimum_at_iteration": force.index(min(force)),
        "final_force": force[-1],
        "newton_updates": k,
        "force_increases": sum(y > x for x, y in itertools.pairwise(force)),
        "linear_dimension": linear[0]["dimension"],
        "linear_nonzeros": linear[0]["stored_nonzeros"],
        "gmres_iterations": sum(s["iterations"] for s in linear),
        "maximum_linear_residual": max(s["true_relative_residual"] for s in linear),
    }


def summarize(folder, record, modes=MODES):
    ref = json.loads(record.read_bytes())
    data = {}
    origins = set()
    for mode in modes:
        path = folder / (mode + ".jsonl")
        events = [json.loads(line) for line in path.read_bytes().splitlines()]
        row = validate(events, ref, mode)
        origins.add((events[0]["parent"], events[0]["binary"], row["first_force"]))
        data[mode] = row | {"trace_sha256": sha(path)}
    require(len(origins) == 1, "different parent, binary or initial force")
    parent, binary, _ = origins.pop()
    return {
        "schema": "griffiths-single-trial/1",
        "parent_sha256": parent,
        "result_sha256": ref["files_sha256"]["result.json"],
        "probe_sha256": binary,
        "progress_from": ref["attempts"][-1]["progress_from"],
        "progress_to": ref["attempts"][-1]["progress_to"],
        "rows": data,
        "full_gravity": False,
        "five_percent_verdict": "indeterminate",
    }


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("folder", type=Path)
    cli.add_argument("--record", type=Path, default=HERE.parent / "xy2-cutback.json")
    args = cli.parse_args()
    info = summarize(args.folder, args.record)
    with (args.folder / "comparison.json").open("x", newline="\n") as out:
        print(json.dumps(info, indent=2, allow_nan=False), file=out)
