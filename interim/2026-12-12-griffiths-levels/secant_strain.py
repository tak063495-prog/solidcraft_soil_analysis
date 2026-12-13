"""Reconstruct engineering strain increments from one retained secant pair."""

import argparse
import hashlib
import json
import math
import sys
from pathlib import Path

import numpy as np
from audit_level import ROOT
from fem_reference import Geometry, cells

sys.path.insert(0, str(ROOT / "scripts"))
sys.path.insert(0, str(ROOT / "tools"))
from export_stage_diagnostics import attempt, job_events, job_header, job_trial
from slope_section import array, checked_history, read_snapshot, require, verified_job


def maximum(mesh, delta, limit):
    """Use the solver quadrature, not a nodal approximation or a corner strain."""
    require(math.isfinite(limit) and limit > 0, "invalid material substep")
    step = array(delta, (len(mesh["nodes"]), 3))
    geometry = Geometry(mesh)
    peak = None
    total = above = 0
    for k in range(len(cells(mesh))):
        info = geometry.volume(k)
        strains = info["b"] @ step[info["nodes"]].reshape(-1)
        size = np.abs(strains).sum(axis=1)
        require(np.isfinite(size).all(), "invalid strain")
        i = int(np.argmax(size))
        if peak is None or size[i] > peak["strain_l1"]:
            peak = {
                "element": k,
                "local_point": i,
                "strain_l1": float(size[i]),
                "required": max(1, math.ceil(float(size[i]) / limit)),
            }
        above += int((size > limit).sum())
        total += int(size.size)
    require(peak is not None, "no material points")
    return {**peak, "points": total, "over_one_substep": above, "limit": limit}


def partitions(rows, events):
    """Bind the retained trial history to its events, without consuming a later trial."""
    zero = []
    histories = []
    cursor = 0.0
    events = iter(events)
    for i, trial in enumerate(rows, 1):
        row = attempt(trial, cursor)
        start = next(events, None)
        require(
            start
            and start["kind"] == "attempt_started"
            and start["stage_index"] == 0
            and start["stage"] == trial["stage"]
            and start["progress"] == row["target"],
            "different trial start",
        )
        sweeps = job_trial(events, 0, trial["stage"], row)
        cursor = row["committed"]
        if trial["accepted"]:
            require(len(sweeps) == 1, "expected a single accepted slope equilibrium")
            steps = sweeps[0]["steps"]
            counts = [s["partitions"] for s in steps]
            require(
                min(counts) > 0 and counts == sorted(counts),
                "invalid material partitions",
            )
            histories.append(counts)
            if row["newton"] == 0:
                zero.append(
                    {"attempt": i, "end": cursor, "maximum_partitions": counts[-1]}
                )
    require(histories and rows[-1]["accepted"], "missing terminal acceptance")
    return {
        "accepted": len(histories),
        "zero_corrections": zero,
        "last_maxima": histories[-1],
    }


def assess(mesh_path, folder, job_folder=None):
    raw = mesh_path.read_bytes()
    job = verified_job(
        (folder / "job.json").read_bytes(), hashlib.sha256(raw).hexdigest()
    )
    rec, run = read_snapshot(folder, job)
    count = rec["generation"] * job["binding"]["checkpoint_interval"]
    rows = checked_history(run, count, [])
    geo = run["geostatic"]
    start = geo.get("secant_previous")
    require(start is not None, "expected a saved displacement predictor")
    mesh = json.loads(raw)
    end = geo["last_committed"]
    active = end["active_elements"]
    require(len(active) == len(cells(mesh)) and all(active), "expected a full slope")
    shape = (len(mesh["nodes"]), 3)
    delta = array(end["displacement_m"], shape) - array(start["displacement_m"], shape)
    extra = {}
    if job_folder is not None:
        binding, status = job_header(job_folder)
        require(
            status["job_id"] == job["job_id"] and binding["parent_job_id"] is None,
            "expected the original job",
        )
        events = list(job_events(job_folder, status, {}, published_prefix=True))
        extra["history"] = partitions(rows, events)
    return {
        **extra,
        "checkpoint_sha256": rec["checkpoint_sha256"],
        "start": start["progress"],
        "end": geo["progress"],
        "newton": rows[-1]["newton_iterations"],
        **maximum(mesh, delta, run["case"]["settings"]["material_maximum_substep"]),
    }


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("mesh", type=Path)
    cli.add_argument("generation", type=Path)
    cli.add_argument(
        "--job", type=Path, help="compare Newton history with the original job"
    )
    args = cli.parse_args()
    print(
        json.dumps(
            assess(args.mesh, args.generation, args.job), indent=2, allow_nan=False
        )
    )
