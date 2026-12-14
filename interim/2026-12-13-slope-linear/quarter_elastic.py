"""Check all 16,605 reflected nodal vectors against a full elastic control at 1/4 load."""

import argparse
import json
import sys
from pathlib import Path

import numpy as np
from depth_elastic import (
    GEOMETRY,
    HERE,
    REFERENCE,
    check,
    load,
    load_reference,
    require,
    slope_mesh,
    solve,
)
from experiment import PREVIOUS, ROOT
from griffiths_half import correspondence, slab
from griffiths_prism import reflect_upper

sys.path.insert(0, str(ROOT / "scripts"))
from slope_section import (
    checked_history,
    point_fields,
    read_snapshot,
    sha,
    verified_job,
)

OUT = HERE / "quarter-elastic.json"


def compare(folder):
    record = load(PREVIOUS / "fine-half-1.json")
    mesh = slab(slope_mesh(load(GEOMETRY), 2)[0])
    full = reflect_upper(slope_mesh(load(GEOMETRY), 2, 2)[0], pair_quadrature=True)
    for k, src in (("front_mesh_sha256", mesh), ("reflected_mesh_sha256", full)):
        require(
            sha(json.dumps(src, indent=2).encode()) == record[k], "different geometry"
        )
    job = verified_job((folder / "job.json").read_bytes(), record["front_mesh_sha256"])
    rec, run = read_snapshot(folder, job)
    require(
        job["job_id"] == record["job_id"]
        and rec == record["front"]["source"]
        and rec["generation"] == 1,
        "different first checkpoint",
    )
    checked_history(run, 8, [])
    geo = run["geostatic"]
    require(geo["progress"] == 0.25, "expected quarter gravity")
    state = geo["last_committed"]
    points, eq = point_fields(state, 4800)
    require(
        not eq.any()
        and all(
            p["last_return"] == "elastic"
            and p["plastic_work_kpa"] == 0
            and not any(p["plastic_strain_compression_positive"])
            for p in points
        ),
        "plastic history before elastic comparison",
    )
    a, b = correspondence(mesh, full)
    ref = load_reference(REFERENCE)
    u, stats = solve(
        full,
        ref["material"]
        | {"unit_weight_kn_m3": ref["material"]["unit_weight_kn_m3"] / 4},
    )
    v = np.empty_like(u)
    front = np.array(state["displacement_m"])
    require(np.all(front[:, 1] == 0), "different transverse constraints")
    v[a] = v[b] = front[:, [0, 2]]
    diff = np.linalg.norm(u - v, axis=1)
    ratio = float(np.linalg.norm(u - v) / np.linalg.norm(u))
    require(ratio < 1e-8 and diff.max() < 1e-10, "incompatible elastic solution")
    return {
        "checkpoint_sha256": rec["checkpoint_sha256"],
        "elastic_control": stats,
        "nodes": len(v),
        "max_change_m": float(diff.max()),
        "relative_l2": ratio,
        "progress": geo["progress"],
        "benchmark_verdict": None,
    }


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("snapshot", type=Path)
    cli.add_argument("--check", action="store_true")
    args = cli.parse_args()
    data = compare(args.snapshot)
    if args.check:
        check(load(OUT), data)
    else:
        with OUT.open("x", encoding="utf8", newline="\n") as f:
            print(json.dumps(data, indent=2, allow_nan=False), file=f)
    print(data["nodes"], data["max_change_m"], data["relative_l2"])
