"""Audit the original two-layer r500 job without assuming front/back symmetry."""

import argparse
import gzip
import hashlib
import json
from pathlib import Path

import numpy as np
from audit_level import sha
from audit_managed import require
from capture_depth import FULL_MESH, checked_generation
from fine_check import depth_metrics, positions
from fine_half import geometry, validate
from fine_history import PAGE, aggregate, audit_path, embedded, totals, unpack
from half_force import Assembly
from half_path import audit_half as audit_stages
from half_path import frame
from retain import check_stages
from secant_path import read, read_snapshot
from slope_section import read_failed, read_final


def verify_record(d, expected, previous=None):
    state = d["full"]
    rec = state["source"]
    gen = rec["generation"]
    require(
        d["mesh_sha256"] == FULL_MESH
        and d["independent_full_width_solve"] is True
        and d["benchmark_verdict"] is None
        and state["measured"]["force_passed"] is True
        and 0 <= state["measured"]["relative_force"] <= 1e-8
        and abs(state["measured"]["vertical_kn"] + 4400 * state["progress"]) < 1e-7
        and state["progress"] == state["accepted"][-1]
        and 0 < state["progress"] <= 1,
        "wrong full-width record",
    )
    if expected == "end":
        require(gen in ("final", "stopped"), "not a terminal record")
    else:
        require(
            type(gen) is int
            and gen == expected
            and rec["job_id"] == d["job_id"]
            and len(state["accepted"]) == 8 * gen,
            "wrong recovery series",
        )
    if gen == "final":
        require(state["progress"] == 1, "missing full gravity")
        check_stages(d["verification"], 9600)
    else:
        require(
            d["verification"] is None and d["full_displacement_metrics"] is None,
            "premature score",
        )
    if previous is not None:
        old = previous["full"]
        require(
            d["job_id"] == previous["job_id"]
            and (
                state["progress"] > old["progress"]
                or (gen == "stopped" and state["progress"] == old["progress"])
            )
            and all(
                state[k][: len(old[k])] == old[k] for k in ("accepted", "rejected")
            ),
            "discontinuous load history",
        )


def snapshot(job, meta, generation):
    if generation is None:
        state = read(job / "status.json")["state"]
        require(state in ("failed", "succeeded"), "job still in progress")
        reader = read_final if state == "succeeded" else read_failed
        return reader(job, meta)
    require(type(generation) is int and generation > 0, "wrong generation")
    folder = job.with_name(job.name + "-snapshots") / f"generation-{generation}"
    require(read(folder / "job.json") == meta, "different archived job")
    rec, run = read_snapshot(folder, meta)
    require(rec["generation"] == generation, "wrong recovery number")
    checked_generation(run, generation)
    require(not run["geostatic"]["complete"], "verify the final result after hold")
    return rec, run


def maximum(delta, xz, sites):
    """Vector maximum across planes, with zero-based plane and original reference id."""
    index = {int(site): j + 1 for j, site in enumerate(sites)}
    norms = np.linalg.norm(delta, axis=-1)
    plane, site = np.unravel_index(norms.argmax(), norms.shape)
    return {
        "mm": float(norms[plane, site] * 1000),
        "plane": int(plane),
        "xz_m": xz[site].tolist(),
        "reference_node": index.get(int(site)),
    }


def same_load(summary, history, values, xz, sites):
    matches = [f for f in history["frames"] if f["progress"] == summary["progress"]]
    if not matches:
        return None
    require(len(matches) == 1, "ambiguous load")
    row = matches[0]
    ref = read(audit_path(row["source"], row["source"] == "final"))
    require(
        ref["front"]["progress"] == summary["progress"]
        and ref["reflected_mesh_sha256"] == FULL_MESH
        and not ref["independent_full_width_solve"],
        "different reference source",
    )
    paired = unpack(row, "displacement_m")[[0, 1, 2, 1, 0]]
    diff = values - paired
    return {
        "half_job": history["job_id"],
        "half_source": row["source"],
        "half_audit_sha256": row["audit_sha256"],
        "same_steps": all(
            summary[k] == ref["front"][k] for k in ("accepted", "rejected")
        ),
        "maximum": maximum(diff, xz, sites),
        "max_mm_per_plane": (1000 * np.linalg.norm(diff, axis=-1).max(1)).tolist(),
        "reflected_gap_mm": ref["reference_three"]["gap_mm"],
    }


def material_summary(fields, model, history):
    # Each half has 1,600 prisms, with three 27-point tetrahedra per prism.
    blocks = aggregate(fields["eq"], fields["work"], model.weights)
    volumes = np.array(history["volume_m3"])
    require(blocks.shape == (3200, 5), "wrong prism count")
    np.testing.assert_allclose(
        model.weights.reshape(3200, 81).sum(axis=1),
        np.tile(volumes, 2),
        rtol=1e-12,
        atol=1e-15,
    )
    return {
        "front": totals(blocks[:1600], volumes),
        "back": totals(blocks[1600:], volumes),
        "full": totals(blocks, np.tile(volumes, 2)),
    }


def measures(mesh, summary, history, u, audited):
    _, grid, sites, xz = positions(mesh)
    require(u.shape == (16605, 3), "wrong shape")
    for key, dim in (("fixed_x", 0), ("fixed_z", 2)):
        require(np.all(u[mesh["node_sets"][key], dim] == 0), "restraint changed")
    require(
        not audited
        or (
            summary["source"]["generation"] == "final"
            and summary["progress"] == 1
            and summary["measured"]["force_passed"]
        ),
        "premature scoring",
    )
    metrics = depth_metrics(mesh, u, audited, reflected=False)
    values = u[grid][:, :, [0, 2]]
    return {
        **metrics,
        "mirror_difference": maximum(values[:2] - values[[4, 3]], xz, sites),
        "at_same_load": same_load(summary, history, values, xz, sites),
    }


def analyze(job, generation, solver):
    require(__debug__, "assertions required")
    job = job.resolve(strict=True)
    meta = validate(job, FULL_MESH)
    mesh = geometry()[1]
    model = Assembly(mesh, read(job / "inputs/ground.json"))
    rec, run = snapshot(job, meta, generation)
    summary, fields = frame(model, run, rec, [], meta["binding"]["identity"])
    del run
    # Only the successful terminal job is eligible for verification and scoring.
    audit = None
    if rec["generation"] == "final":
        audit = audit_stages(job, meta, solver, rec)
    require(validate(job, FULL_MESH) == meta, "changed input")
    if generation is None:
        status = read(job / "status.json")
        require(
            sha(job / status["artifact"])
            == status["artifact_sha256"]
            == rec["result_sha256"],
            "changed terminal state",
        )
    history = embedded(PAGE)
    u = fields["u"]
    raw = u[:, [0, 2]].astype("<f8").tobytes()
    return {
        "job_id": meta["job_id"],
        "mesh_sha256": FULL_MESH,
        "independent_full_width_solve": True,
        "full": summary,
        "verification": audit,
        "materials": material_summary(fields, model, history),
        "xz_field_sha256": hashlib.sha256(raw).hexdigest(),
        **measures(mesh, summary, history, u, audit is not None),
        "benchmark_verdict": None,
    }, raw


def load_field(path, data):
    raw = gzip.decompress(path.with_suffix(".bin.gz").read_bytes())
    require(
        len(raw) == 16605 * 2 * 8
        and hashlib.sha256(raw).hexdigest() == data["xz_field_sha256"],
        "different displacement data",
    )
    u = np.zeros((16605, 3))
    u[:, [0, 2]] = np.frombuffer(raw, dtype="<f8").reshape(16605, 2)
    return u


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("job", type=Path)
    cli.add_argument("output", type=Path)
    mode = cli.add_mutually_exclusive_group(required=True)
    mode.add_argument("--generation", type=int)
    mode.add_argument("--terminal", action="store_true")
    cli.add_argument("--solver", type=Path)
    cli.add_argument("--check", action="store_true")
    args = cli.parse_args()
    out = args.output
    binary = out.with_suffix(".bin.gz")
    require(
        out.suffix == ".json"
        and (args.check or not out.exists() and not binary.exists()),
        "use new output names",
    )
    data, raw = analyze(args.job, args.generation, args.solver)
    if not args.check:
        payload = json.dumps(data, indent=2, allow_nan=False) + "\n"
        with binary.open("xb") as stream:
            stream.write(gzip.compress(raw, mtime=0))
        with out.open("x", encoding="utf8", newline="\n") as stream:
            stream.write(payload)
    require(
        read(out) == data and gzip.decompress(binary.read_bytes()) == raw,
        "different full-width record",
    )
    print(
        data["full"]["progress"],
        data["full"]["measured"],
        data["reference_three"],
        data["at_same_load"],
    )
