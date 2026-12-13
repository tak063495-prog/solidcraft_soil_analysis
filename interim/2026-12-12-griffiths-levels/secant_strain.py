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


def assess(mesh_path, folder):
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
    return {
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
    args = cli.parse_args()
    print(json.dumps(assess(args.mesh, args.generation), indent=2, allow_nan=False))
