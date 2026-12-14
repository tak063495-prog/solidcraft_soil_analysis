"""Compare like-for-like load points using verified secant and depth-split jobs."""

import argparse
import json
from pathlib import Path

import numpy as np
from audit_level import DEPTH_X, HERE, REFERENCE, SECANT, comparison, sha
from audit_managed import original, require
from griffiths_prism import split
from retain import verify
from secant_path import accepted, checked_history, read, read_snapshot, verified_job

OUT = HERE / "depth-response.json"


def get_state(run, mapping, source, final):
    require(run["provenance"] == source["identity"], "different snapshot identity")
    geo = run["geostatic"]
    progress = geo["progress"]
    steps = accepted(geo["attempts"], progress)
    if final:
        require(
            run["complete"] and geo["complete"] and progress == 1, "incomplete load"
        )
        checked_history(run, len(steps["rows"]), [], final=True)
    u = np.asarray(geo["last_committed"]["displacement_m"])
    require(
        u.shape == (2583, 3) and np.isfinite(u).all() and np.all(u[:, 1] == 0),
        "wrong displacement layout",
    )
    return progress, steps, u[mapping][:, :, [0, 2]]


def series(job, snapshots, tag, mapping):
    archive = HERE / tag
    samples = verify(archive)
    level = read(archive / "level.json")
    source = read(archive / "source.json")
    binding, status = original(job)
    require(
        status["state"] == "succeeded"
        and source["job_id"] == status["job_id"]
        and binding["identity"] == source["identity"]
        and source["binding_sha256"] == sha(job / "job.json")
        and sha(job / "status.json") == source["status_sha256"]
        and sha(job / "progress.jsonl") == source["progress_sha256"]
        and sha(job / "result.json")
        == level["files_sha256"]["result.json"]
        == source["result_sha256"]
        and level["folder"] == tag
        and sha(archive / "level.json") == source["level_sha256"],
        "wrong audited source",
    )
    points = {}
    histories = []
    for gen in (3, 4):
        folder = snapshots / f"generation-{gen}"
        require(
            sha(folder / "job.json") == source["binding_sha256"], "wrong checkpoint job"
        )
        manifest = verified_job(
            (folder / "job.json").read_bytes(), source["files_sha256"]["mesh.json"]
        )
        rec, run = read_snapshot(folder, manifest)
        require(rec["generation"] == gen, "wrong generation")
        checked_history(run, 8 * gen, [])
        t, steps, u = get_state(run, mapping, source, False)
        histories.append(run["geostatic"]["attempts"])
        points[str(gen)] = (t, steps, u, rec["checkpoint_sha256"])
        del run
    result = read(job / "result.json")
    t, steps, u = get_state(result, mapping, source, True)
    require(
        np.array_equal(u, np.asarray([samples[d] for d in comparison.DEPTHS])),
        "retained field mismatch",
    )
    for (progress, path, _, _), history in zip(points.values(), histories, strict=True):
        require(
            history == result["geostatic"]["attempts"][: len(history)]
            and path == accepted(result["geostatic"]["attempts"], progress),
            "checkpoint history changed",
        )
    points["final"] = (t, steps, u, source["result_sha256"])
    return points


def statistics(u):
    gaps = np.max(np.linalg.norm(u[:, None] - u[None, :], axis=-1), axis=(0, 1)) * 1000
    return {
        "node_102_mm": float(gaps[101]),
        "gap_mm": float(np.max(gaps)),
        "gap_node": int(np.argmax(gaps)) + 1,
        "rms_gap_mm": float(np.sqrt(np.mean(gaps**2))),
        "max_displacement_mm": float(np.linalg.norm(u, axis=-1).max() * 1000),
    }


def paired(left, right):
    t, a, x, ha = left
    stop, b, y, hb = right
    require(t == stop, "different loads")
    require(x.shape == y.shape == (3, 661, 2), "wrong site count")
    delta = np.linalg.norm(y - x, axis=-1) * 1000
    plane, node = np.unravel_index(delta.argmax(), delta.shape)

    def summary(path, u, h):
        return {
            "sha256": h,
            "accepted": len(path["rows"]),
            "rejected": len(path["rejections"]),
            "newton": path["corrections"],
            "gmres": path["iterations"],
            **statistics(u),
        }

    return {
        "progress": t,
        "same_acceptances": [s["progress"] for s in a["rows"]]
        == [s["progress"] for s in b["rows"]],
        "same_rejected_steps": a["rejections"] == b["rejections"],
        "original": summary(a, x, ha),
        "x": summary(b, y, hb),
        "max_change_mm": float(delta[plane, node]),
        "depth_m": float(comparison.DEPTHS[plane]),
        "node": int(node) + 1,
    }


def measure(job, snapshots, other, other_snapshots):
    reference = comparison.load_reference(REFERENCE)
    mesh = read(job / "inputs/mesh.json")
    require(split(mesh) == read(other / "inputs/mesh.json"), "different split")
    for name in ("inputs/ground.json", "inputs/case.json", "solver/soil-fem-3d.exe"):
        require(sha(job / name) == sha(other / name), "different controls")
    indices = comparison.sample_nodes(mesh, reference)
    mapping = np.asarray([indices[d] for d in comparison.DEPTHS])
    a = series(job, snapshots, SECANT, mapping)
    b = series(other, other_snapshots, DEPTH_X, mapping)
    return {k: paired(a[k], b[k]) for k in a}


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    for name in ("job", "snapshots", "other", "other_snapshots"):
        cli.add_argument(name, type=Path)
    cli.add_argument("--check", action="store_true")
    cli.add_argument("--output", type=Path, default=OUT)
    args = cli.parse_args()
    if not __debug__:
        raise ValueError("checks must be enabled")
    data = measure(
        args.job.resolve(), args.snapshots, args.other.resolve(), args.other_snapshots
    )
    if args.check:
        require(data == read(args.output), "different depth comparison")
    else:
        with args.output.open("x", encoding="utf8", newline="\n") as out:
            print(json.dumps(data, indent=2, allow_nan=False), file=out)
    for k, row in data.items():
        print(k, row["progress"], row["same_acceptances"], row["max_change_mm"])
