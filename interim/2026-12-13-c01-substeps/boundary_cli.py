"""Check interruption and restart through the public soil-fem-3d JSON interface."""

import argparse
import hashlib
import json
from pathlib import Path

from uniform import GROUND, HERE, MESH, read, require, save, sha


def deterministic(raw):
    """The numerical replay must agree even in the linear reports. Ignore wall clocks only."""

    def remove_times(pairs):
        require(len(pairs) == len(dict(pairs)), "duplicate JSON member")
        return {k: v for k, v in pairs if k != "elapsed_seconds"}

    return json.loads(raw, object_pairs_hook=remove_times)


def signature(run):
    return hashlib.sha256(
        json.dumps(run, sort_keys=True, separators=(",", ":"), allow_nan=False).encode()
    ).hexdigest()


def attempts(run):
    return run["geostatic"]["attempts"] + run["attempts"]


def checkpoint_count(run):
    require(run["complete"], "unfinished reference calculation")
    accepted = 0
    for a in attempts(run):
        if a["accepted"]:
            accepted += 1
            if a["stage"] == "recontact" and 0.5 <= a["progress_to"] < 1:
                return accepted
    raise ValueError("no interior recontact state")


def verify_trials(run):
    counts = {}
    case = run["case"]
    settings = case["settings"]
    require(not case.get("verification_reject_once_stages"), "injected rejection")
    for a in attempts(run):
        stage = a["stage"]
        row = counts.setdefault(stage, {"accepted": 0, "rejected": 0})
        if a["accepted"]:
            row["accepted"] += 1
            audit = a["joint_path_error"]
            require(
                a["relative_force_residual"] <= settings["relative_force_tolerance"]
                and audit["maximum_slip_error_m"] <= audit["slip_budget_m"]
                and audit["maximum_dissipation_error_kpa_m"]
                <= audit["dissipation_budget_kpa_m"],
                "accepted trial outside tolerance",
            )
        else:
            require(a["committed_state_unchanged_on_rejection"], "failed rollback")
            row["rejected"] += 1
    require(
        len(counts) == 7 and counts["recontact"]["rejected"] > 0,
        "missing natural reclosure retry",
    )
    return counts


def verify_cycle(run):
    expected = {
        "geostatic_equilibration": "stick",
        "shear": "slip",
        "open": "open",
        "recontact": "slip",
        "reverse": "slip",
        "reload": "open",
        "return": "slip",
    }
    ends = []
    for a in attempts(run):
        q = a["joint_path_error"]
        require(q["reject"] is not a["accepted"], "inconsistent decision")
        if not a["accepted"]:
            require(
                a["reason"] == "joint_global_path_error_cutback", "unexpected rejection"
            )
            continue
        require(
            max(
                q["midpoint_relative_force_residual"], q["fine_relative_force_residual"]
            )
            <= run["case"]["settings"]["relative_force_tolerance"],
            "unexpected endpoint force",
        )
        if a["progress_to"] == 1:
            name = a["stage"]
            require(q["fine_status"] == [expected[name]] * 32, "wrong contact status")
            ends.append(name)
    require(ends == list(expected), "incomplete cycle")
    return expected


def audit(work, solver):
    case = read(work / "case.json")
    require(case == read(HERE / "boundary-cli-case.json"), "wrong input case")
    data = [
        deterministic((work / name).read_bytes())
        for name in ("whole.json", "resumed.json", "checkpoint.json")
    ]
    whole, resumed, partial = data
    require(
        whole == resumed and signature(whole) == signature(resumed), "different restart"
    )
    require(
        whole["provenance"]["solver_binary_sha256"] == sha(solver), "different solver"
    )
    target = checkpoint_count(whole)
    prefix = partial["run"]
    steps = attempts(prefix)
    require(
        not prefix["complete"]
        and sum(t["accepted"] for t in steps) == target
        and steps[-1]["accepted"]
        and steps[-1]["stage"] == "recontact"
        and steps == attempts(whole)[: len(steps)]
        and prefix["provenance"] == whole["provenance"],
        "unexpected checkpoint prefix",
    )
    require(
        case["settings"]["mc_seed_void_ratio"] is True
        and case["joint_system"]["global_step_control"]["path_error"][
            "one_sided_reclosure"
        ]
        is True
        and all(
            whole["case"]["settings"][key] == case["settings"][key]
            for key in ("mc_seed_void_ratio", "boundary_refinements")
        )
        and whole["case"]["joint_system"]["global_step_control"]
        == case["joint_system"]["global_step_control"],
        "wrong options",
    )
    return {
        "solver_sha256": sha(solver),
        "ground_sha256": sha(GROUND),
        "mesh_sha256": sha(MESH),
        "input_sha256": sha(work / "case.json"),
        "stage_counts": verify_trials(whole),
        "endpoint_status_at_all_32_points": verify_cycle(whole),
        "checkpoint_accepted": target,
        "checkpoint_progress": steps[-1]["progress_to"],
        "frames": len(whole["frames"]),
        "replayed_run_without_elapsed_seconds_sha256": signature(whole),
        "files": {
            name: sha(work / name)
            for name in ("whole.json", "checkpoint.json", "resumed.json")
        },
    }


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("work", type=Path)
    cli.add_argument("--solver", type=Path)
    cli.add_argument("--output", type=Path)
    args = cli.parse_args()
    if args.output is None:
        print(checkpoint_count(read(args.work / "whole.json")))
    else:
        if not args.solver:
            cli.error("provide --solver with --output")
        save(args.output, audit(args.work, args.solver))
