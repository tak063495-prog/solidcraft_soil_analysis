"""Keep verified recovery generations from the two-layer and half-width jobs."""

import argparse
import tempfile
import time
from pathlib import Path

from audit_level import MIRROR, PAIRED, PRISMS, STRAIGHT
from secant_path import checked_history, read, read_snapshot, require, sha, verified_job

HALF_MESH = "d786d99af9a840e39172bc0746a92b5ce67f49f9ddfa65b48793141caae98e14"
FINE_MESH = "369d19aec9155686ee6165d01d5270ee8248cb51601e45b5d1f87b0361f768d0"
FULL_MESH = "f3d8859dd13b0f8559d975e2433f3d3f5d0ce5ca8b45dd1e7bdcfa9c44f9d487"


def retained(initial, held):
    """A zero-increment return changes its branch label without plastic evolution."""
    keys = ("displacement_m", "active_elements", "applied_nodal_load_kn")
    require(
        all(held[k] == initial[k] for k in keys), "different held displacement or load"
    )
    a, b = initial["material_states"], held["material_states"]
    require(
        len(a) == len(b)
        and all(
            x.keys() == y.keys()
            and y["last_return"] in (x["last_return"], "elastic")
            and all(x[k] == y[k] for k in x if k != "last_return")
            for x, y in zip(a, b, strict=True)
        ),
        "different retained materials",
    )
    return sum(x["last_return"] != y["last_return"] for x, y in zip(a, b, strict=True))


def checked_generation(run, generation):
    geo = run["geostatic"]
    if not geo["complete"]:
        checked_history(run, generation * 8, [])
        return
    hold = run["attempts"]
    require(len(hold) <= 1, "unexpected construction history")
    checked_history(run, generation * 8 - len(hold), [], after_gravity=True)
    state = run["last_committed"]
    if not hold:
        require(state == run["frames"][0]["state"], "different initial frame")
        return
    step = hold[0]
    require(
        step["stage"] == "retain_full_gravity_state"
        and step["accepted"] is True
        and step["progress_from"] == 0
        and step["progress_to"] == 1
        and step["newton_iterations"] == 0
        and 0 <= step["relative_force_residual"] <= 1e-8
        and state["stage_index"] == 1
        and state["stage_progress"] == 1,
        "different hold checkpoint",
    )
    retained(geo["last_committed"], state)


def capture(job, last_verified=None):
    archive = job.with_name(job.name + "-snapshots")
    pin = read(job.with_name(job.name + "-input.json"))
    variants = {
        "two_layer_straight": (PRISMS[STRAIGHT], 2400, 4305),
        "two_layer_mirror": (PRISMS[MIRROR], 2400, 4305),
        "two_layer_paired": (PRISMS[PAIRED], 2400, 4305),
        "front_half": (HALF_MESH, 1200, 2583),
        "fine_front_half": (FINE_MESH, 4800, 9963),
        "fine_full_paired": (FULL_MESH, 9600, 16605),
    }
    require(
        variants.get(pin["order"])
        == (pin["files_sha256"]["inputs/mesh.json"], pin["elements"], pin["nodes"]),
        "wrong two-layer or half-width job",
    )
    require(sha(job / "job.json") == pin["binding_sha256"], "modified job")
    raw = (job / "job.json").read_bytes()
    meta = verified_job(raw, pin["files_sha256"]["inputs/mesh.json"])
    require(
        meta["job_id"] == pin["job_id"] and meta["binding"]["checkpoint_interval"] == 8,
        "wrong identity or interval",
    )
    status = read(job / "status.json")
    require(status["job_id"] == pin["job_id"], "wrong status")
    if not (job / "recovery.json").exists():
        return status["state"], 0
    rec = read(job / "recovery.json")
    gen = rec["generation"]
    require(
        type(gen) is int and gen > 0 and rec["job_id"] == meta["job_id"],
        "unexpected generation",
    )
    out = archive / f"generation-{gen}"
    if out.exists():
        require(
            read(out / "recovery.json") == rec
            and (out / "job.json").read_bytes() == raw,
            "conflicting generation",
        )
        if gen != last_verified or status["state"] not in ("prepared", "running"):
            _, saved = read_snapshot(out, meta)
            checked_generation(saved, gen)
        return status["state"], gen
    files = {"job.json": raw}
    current, run = read_snapshot(job, meta, files)
    if current != rec:
        return "running", 0
    checked_generation(run, gen)
    require(
        len(run["geostatic"]["last_committed"]["displacement_m"]) == pin["nodes"]
        and len(run["geostatic"]["last_committed"]["active_elements"])
        == pin["elements"],
        "wrong layout",
    )
    archive.mkdir(exist_ok=True)
    with tempfile.TemporaryDirectory(dir=archive) as tmp:
        dest = Path(tmp) / "snapshot"
        dest.mkdir()
        for name, blob in files.items():
            with (dest / name).open("xb") as stream:
                stream.write(blob)
        require(
            sha(dest / current["checkpoint"]) == current["checkpoint_sha256"],
            "corrupt snapshot",
        )
        dest.rename(out)
    print(job.name, gen, run["geostatic"]["progress"], flush=True)
    return status["state"], gen


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("job", type=Path)
    cli.add_argument("--watch", type=int)
    args = cli.parse_args()
    require(args.watch is None or 5 <= args.watch <= 3600, "bad watch interval")
    last_verified = None
    while True:
        try:
            state, last_verified = capture(args.job, last_verified)
        except ValueError as e:
            if not args.watch or "recovery changed while reading" not in str(e):
                raise
            state = "running"
        if not args.watch or state not in ("prepared", "running"):
            break
        time.sleep(args.watch)
