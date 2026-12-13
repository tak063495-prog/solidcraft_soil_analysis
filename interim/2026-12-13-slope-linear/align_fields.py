"""Compare two accepted 4,800-cell slope states after matching their gravity fraction."""

import argparse
import hashlib
import json
import sys
from pathlib import Path

import numpy as np
from align_trace import GENERATIONS, target, verify
from compare import canonical, load, require
from experiment import ROOT, replay
from span_fields import GLOBAL, MATERIAL, compare_states, state, validate_state

sys.path.insert(0, str(ROOT / "scripts"))
from slope_section import (
    checked_history,
    quadrature,
    read_snapshot,
    section,
    verified_job,
)

H7 = "0c99e1cc692c7ef68bcef912f23683c4b6c3b725b663c725a7bdab5b1cd215df"


def settings(case, h7):
    both = dict(case)
    data = dict(case["settings"])
    require(
        data.pop("geostatic_aitken", False) is h7
        and data.pop("tangent_perturbation") == (1e-7 if h7 else 1e-9)
        and data["relative_force_tolerance"] == 1e-8
        and data["relative_linear_tolerance"] == 1e-10,
        "different settings",
    )
    both["settings"] = data
    return both


def read_slot(path, mesh, generation, job_id, h7):
    job = verified_job((path / "job.json").read_bytes(), replay.sha(mesh))
    require(
        job["job_id"] == job_id and job["binding"]["checkpoint_interval"] == 8,
        "different job",
    )
    rec, run = read_snapshot(path, job)
    require(rec["generation"] == generation, "different generation")
    attempts = checked_history(run, 8 * generation, [])
    expected = target(generation) - (0 if h7 else 1 / 1024)
    require(run["geostatic"]["progress"] == expected, "unmatched load")
    _, corners, volumes, _, _ = section(load(mesh))
    points = run["integration_points"]
    weights = quadrature(points, volumes, corners).ravel()
    reference = {
        "setting": settings(run["case"], h7),
        "ground": run["ground"],
        "seed": hashlib.sha256(canonical(run["geostatic"]["seed"])).hexdigest(),
        "quadrature": hashlib.sha256(canonical(points)).hexdigest(),
    }
    tally = {
        "accepted": 8 * generation,
        "rejected": len(attempts) - 8 * generation,
        "force": attempts[-1]["relative_force_residual"],
        "last_newton": attempts[-1]["newton_iterations"],
        "accepted_newton": sum(
            r["newton_iterations"] for r in attempts if r["accepted"]
        ),
        "accepted_linear": sum(
            s["iterations"]
            for r in attempts
            if r["accepted"]
            for s in r["linear_solves"]
        ),
    }
    return rec, reference, weights, tally, run["last_committed"] if h7 else None


def volume(a, b, weights):
    left, right = a["material_states"], b["material_states"]
    require(
        weights.shape == (len(left),)
        and len(left) == len(right) > 0
        and np.isfinite(weights).all()
        and (weights > 0).all(),
        "unexpected integration weights",
    )
    mismatched = np.array(
        [x["last_return"] != y["last_return"] for x, y in zip(left, right, strict=True)]
    )
    out = {}
    for key in MATERIAL:
        x, y = [
            np.array([p[key] for p in points], dtype=float).reshape(len(left), -1)
            for points in (left, right)
        ]
        base = float(np.sum(weights[:, None] * x**2))
        delta = float(np.sum(weights[:, None] * (x - y) ** 2))
        require(np.isfinite([base, delta]).all(), "nonfinite field")
        out[key] = {
            "relative": (delta / base) ** 0.5 if base else None,
            "rms": float((delta / weights.sum()) ** 0.5),
            "fraction_difference_squared_at_label_change": float(
                np.sum(weights[mismatched, None] * (x[mismatched] - y[mismatched]) ** 2)
                / delta
            )
            if delta
            else None,
        }
    return {
        "volume_m3": float(weights.sum()),
        "return_mismatch_fraction": float(weights[mismatched].sum() / weights.sum()),
        "fields": out,
    }


def compare(work, job, peer, generation):
    trace = verify(work, job, generation)
    source = work / str(generation)
    mesh = source / "mesh.json"
    _, original, w, steps, _ = read_slot(
        source, mesh, generation, trace["job_id"], False
    )
    rec, other, weights, recorded, observed = read_slot(
        peer, mesh, generation, H7, True
    )
    require(
        original == other and np.array_equal(w, weights),
        "different case, initial state or points",
    )
    projected = state(
        source / "state.json", trace["state_sha256"], end=target(generation)
    )
    validate_state(observed, end=target(generation))
    require(
        all(projected[k] == observed[k] for k in GLOBAL if k != "displacement_m"),
        "different forces",
    )
    steps["accepted"] += 1
    steps["accepted_newton"] += trace["newton"]
    steps["accepted_linear"] += trace["linear"]
    steps.update(force=trace["force"], last_newton=trace["newton"])
    result = compare_states(projected, observed)
    return {
        "trace": trace,
        "peer_id": H7,
        "peer_generation": rec["generation"],
        "peer_sha256": rec["checkpoint_sha256"],
        "seed_sha256": original["seed"],
        "points_sha256": original["quadrature"],
        "h9": steps,
        "h7": recorded,
        **result,
        "weighted": volume(projected, observed, weights),
    }


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("work", type=Path)
    cli.add_argument("job", type=Path)
    cli.add_argument("peer", type=Path)
    cli.add_argument("generation", type=int, choices=GENERATIONS)
    cli.add_argument("output", type=Path)
    cli.add_argument("--check", action="store_true")
    args = cli.parse_args()
    data = compare(args.work.resolve(), args.job, args.peer, args.generation)
    if args.check:
        require(load(args.output) == data, "changed comparison")
    else:
        with args.output.open("x", encoding="utf8", newline="\n") as f:
            print(json.dumps(data, indent=2, allow_nan=False), file=f)
