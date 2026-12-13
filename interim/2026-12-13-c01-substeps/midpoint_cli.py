"""Compare an installed solver's durable C-01 job with the measured midpoint run."""

import argparse
import json
import math
import sys
from pathlib import Path

import numpy as np
from assess import GRID, STAGES, Fields
from boundary_cli import attempts, deterministic, verify_trials
from current_audit import replay
from mid_reclosure import LEVELS, MID, checked_mid, folder, midpoint
from uniform import CAP, GROUND, HERE, MESH, ROOT, read, require, save, sha

sys.path.insert(0, str(ROOT))
from tools.export_stage_diagnostics import job_data, job_header


def mask(points):
    require(
        len(points) == 32 and set(points) <= {"open", "slip", "stick"},
        "wrong joint statuses",
    )
    return sum((p == "open") << i for i, p in enumerate(points))


def selected(a):
    p = a["joint_path_error"]
    stage = a["stage"]
    return {
        "stage": "geostatic" if stage == "geostatic_equilibration" else stage,
        "from": a["progress_from"],
        "to": a["progress_to"],
        "accepted": a["accepted"],
        "reason": a["reason"],
        "residual": a["relative_force_residual"],
        "rolled_back": a["committed_state_unchanged_on_rejection"],
        "path": {
            "slip": p["maximum_slip_error_m"],
            "slip_budget": p["slip_budget_m"],
            "work": p["maximum_dissipation_error_kpa_m"],
            "work_budget": p["dissipation_budget_kpa_m"],
            "rebalance": p["endpoint_rebalance_from"],
            "event": p.get("friction_event_target"),
            "midpoint": p["midpoint_progress"],
            "rejected": p["reject"],
            "next": p["proposed_increment"],
            "masks": [mask(p[key + "_status"]) for key in ("old", "midpoint", "fine")],
        },
    }


def compare_trials(actual, reference, complete):
    require(
        0 < len(actual) <= len(reference)
        and (len(actual) == len(reference)) == complete,
        "trial count",
    )
    accepted = 0
    for i, a in enumerate(actual):
        ref = reference[i]
        # The public solver omits the measurement-only list of gap triples.
        path = dict(ref["path"])
        path.pop("closing")
        view = selected(a)
        require(view == {**ref, "path": path}, f"different trial {i + 1}")
        if a["accepted"]:
            require(
                a["relative_force_residual"] <= 1e-10 and not view["path"]["rejected"],
                "unbalanced state",
            )
            accepted += 1
        else:
            require(view["rolled_back"] and view["path"]["rejected"], "rollback")
    return accepted


class Endpoints(Fields):
    """Reuse the original C-01 native extraction at all seven frame endpoints."""

    def __init__(self, history):
        super().__init__(history.folder, GRID, "native")
        self.history = history
        self.scalars = 0

    def write(self, stage, time, values):
        require(
            time == 1.0 and stage == self.count and len(self.shapes) == 22,
            "wrong endpoint sequence",
        )
        for name, shape in self.shapes.items():
            expected = self.history.grid(name, GRID)[(stage + 1) * GRID - 1]
            actual = np.asarray(values[name])
            require(
                actual.shape == shape
                and np.isfinite(actual).all()
                and np.array_equal(actual, expected),
                f"different endpoint {name} in {STAGES[stage]}",
            )
            self.scalars += math.prod(shape)
        self.count += 1

    def check(self, frames, complete):
        names = ["initial_equilibrated", *STAGES[1:]]
        require(
            len(frames) <= len(names)
            and [f["name"] for f in frames] == names[: len(frames)],
            "frame order",
        )
        require(not complete or len(frames) == 7, "missing endpoint")
        for i, frame in enumerate(frames):
            state = frame["state"]
            require(
                state["stage_index"] == i and state["stage_progress"] == float(i > 0),
                "wrong stage coordinate",
            )
            self.native(i, 1.0, state)
        return {
            "frames": self.count,
            "fields": self.count * len(self.shapes),
            "scalars": self.scalars,
        }


def fetch(job, checkpoint):
    binding, status = job_header(job)
    if checkpoint:
        record = read(job / "recovery.json")
        require(
            record["job_id"] == status["job_id"]
            and record["checkpoint"]
            in ("recovery-checkpoint-0.json", "recovery-checkpoint-1.json"),
            "wrong snapshot",
        )
        path = job / record["checkpoint"]
        source = record["checkpoint_sha256"]
        generation = record["generation"]
    else:
        require(
            status["state"] == "succeeded" and status["artifact"] == "result.json",
            "unfinished job",
        )
        path = job / "result.json"
        source = status["artifact_sha256"]
        progress = job_data(job)
        require(
            progress["sha256"] == source
            and progress["status"] == "complete"
            and progress["job"]["id"] == status["job_id"],
            "progress mismatch",
        )
        generation = None
    require(sha(path) == source, "artifact changed")
    data = deterministic(path.read_bytes())
    require(sha(path) == source, "artifact changed during read")
    if checkpoint:
        require(
            data["run_sha256"] == record["run_sha256"]
            and data["identity"] == binding["identity"],
            "snapshot binding",
        )
        data = data["run"]
    require(
        data["complete"] is (not checkpoint)
        and data["provenance"] == binding["identity"],
        "incorrect job identity or completion",
    )
    return binding, data, source, generation


def audit(work, job, n, checkpoint=False):
    trial = checked_mid(work)["levels"][str(n)]
    path = folder(work, n)
    history = replay(path, trial)
    expected = read(HERE / "production-wet.json")["solver_sha256"]
    binding, run, artifact, generation = fetch(job, checkpoint)
    hashes = {
        "inputs/mesh.json": sha(MESH),
        "inputs/ground.json": sha(GROUND),
        "inputs/case.json": trial["input_sha256"],
        "solver/soil-fem-3d.exe": expected,
    }
    require(
        binding["files_sha256"] == hashes
        and all(sha(job / k) == v for k, v in hashes.items())
        and run["provenance"]["solver_binary_sha256"] == expected,
        "different input files or executable",
    )
    require(
        binding["checkpoint_interval"] == GRID and run["case"] == midpoint(n),
        "different midpoint settings",
    )
    ref = [json.loads(row) for row in (path / "trace.jsonl").read_bytes().splitlines()]
    rows = attempts(run)
    accepted = compare_trials(rows, ref, run["complete"])
    if checkpoint:
        require(accepted == generation * GRID, "wrong periodic checkpoint")
    else:
        counts = verify_trials(run)
        require(
            all(sum(s.values()) <= CAP for s in counts.values()), "exceeded study cap"
        )
        require(
            accepted == trial["accepted"] and len(rows) == trial["attempts"],
            "different totals",
        )
    ends = Endpoints(history).check(run["frames"], run["complete"])
    return {
        "midpoint_sha256": sha(MID),
        "level": n,
        "checkpoint_generation": generation,
        "binding": hashes,
        "artifact_sha256": artifact,
        "complete": run["complete"],
        "attempts": len(rows),
        "accepted": accepted,
        "rejected": len(rows) - accepted,
        "endpoint_matches": ends,
    }


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("work", type=Path)
    cli.add_argument("job", type=Path)
    cli.add_argument("level", type=int, choices=LEVELS)
    cli.add_argument("--checkpoint", action="store_true")
    options = cli.add_mutually_exclusive_group()
    options.add_argument("--output", type=Path)
    options.add_argument("--check", type=Path)
    args = cli.parse_args()
    result = audit(args.work.resolve(), args.job.resolve(), args.level, args.checkpoint)
    if args.check:
        require(read(args.check) == result, "different run")
    if args.output:
        save(args.output, result)
    print(json.dumps(result, indent=2))
