"""Replay a half-width slope diagnostic and the independent symmetric two-layer job."""

import argparse
import json
import shutil
import tempfile
from pathlib import Path

from audit_level import (
    GEOMETRY,
    HERE,
    PAIRED,
    PRISMS,
    comparison,
    prepare_verifier_case,
    sha,
    slope_mesh,
    two_layer_files,
)
from audit_managed import original, require
from capture_depth import HALF_MESH, retained
from griffiths_half import slab
from half_force import Assembly, delta, mapping, reflect, state_fields
from retain import check_stages
from secant_path import accepted, checked_history, read, read_snapshot, verified_job
from slope_section import read_failed, read_final

OUT = HERE / "half-path.json"


def inputs(job, half):
    manifest = verified_job(
        (job / "job.json").read_bytes(), HALF_MESH if half else PRISMS[PAIRED]
    )
    binding, status = original(job)
    pin = read(HERE / "secant-input.json")
    require(
        manifest["job_id"] == status["job_id"]
        and binding == manifest["binding"]
        and binding["identity"]["solver_binary_sha256"]
        == pin["identity"]["solver_binary_sha256"]
        and all(
            binding["files_sha256"]["inputs/" + k] == pin["files_sha256"][k]
            for k in ("ground.json", "case.json")
        ),
        "unmatched job or inputs",
    )
    mesh = read(job / "inputs/mesh.json")
    expected = (
        slab(slope_mesh(read(GEOMETRY), 1)[0])
        if half
        else json.loads(two_layer_files(PAIRED)["mesh.json"])
    )
    require(mesh == expected, "different mesh")
    return manifest, status, Assembly(mesh, read(job / "inputs/ground.json"))


def audit_half(job, manifest, solver, rec):
    """Keep the established 1 m comparison separate from the 0.5 m verification."""
    require(
        __debug__
        and solver
        and sha(solver) == manifest["binding"]["identity"]["solver_binary_sha256"],
        "trusted original solver needed",
    )
    digests = manifest["binding"]["files_sha256"]
    with tempfile.TemporaryDirectory() as tmp:
        dest = Path(tmp)
        for name in ("mesh.json", "ground.json", "case.json"):
            shutil.copyfile(job / "inputs" / name, dest / name)
            require(sha(dest / name) == digests["inputs/" + name], "source changed")
        prepare_verifier_case(dest, digests["inputs/case.json"])
        shutil.copyfile(job / "result.json", dest / "result.json")
        require(
            sha(dest / "result.json") == rec["result_sha256"], "different solver output"
        )
        comparison.independent_audit(dest, solver)
        first, raw = (
            (dest / "griffiths-independent-audit.log").read_bytes().split(b"\n", 1)
        )
        require(
            first.startswith(
                b"Exported 2 tetra10 frames and raw integration-point frames: "
            ),
            "missing export",
        )
        data = json.loads(raw)
        check_stages(data, len(read(dest / "mesh.json")["tetrahedra"]))
        require(
            sha(dest / "result.json") == rec["result_sha256"]
            and all(
                sha(dest / n) == digests["inputs/" + n]
                for n in ("mesh.json", "ground.json", "case.json")
            )
            and sha(dest / "stages.json") == digests["inputs/case.json"]
            and sha(solver) == digests["solver/soil-fem-3d.exe"],
            "audit files changed",
        )
    return data


def frame(model, run, record, previous, identity):
    generation = record["generation"]
    final = generation == "final"
    failed = generation == "stopped"
    count = record["accepted"] if final or failed else generation * 8
    require(run["provenance"] == identity, "changed result identity")
    history = checked_history(run, count, previous, final=final, stopped=failed)
    geo = run["geostatic"]
    progress = geo["progress"]
    path = accepted(history, progress)
    state = geo["last_committed"]
    fields = state_fields(state, len(model.nodes))
    measured = model.check_run(run, fields)
    if final:
        require(
            len(run["frames"]) == 2
            and run["frames"][-1]["name"] == "retain_full_gravity_state",
            "different retained state",
        )
        measured["last_return_changes_on_hold"] = retained(
            state, run["frames"][-1]["state"]
        )
    return {
        "source": record,
        "progress": progress,
        "accepted": [s["progress"] for s in path["rows"]],
        "rejected": [
            [s["progress_from"], s["progress_to"]] for s in history if not s["accepted"]
        ],
        "accepted_newton": path["corrections"],
        "accepted_gmres": path["iterations"],
        "measured": measured,
        "stop_reason": geo["failure_reason"] if failed else None,
    }, fields


def replay(
    job, meta, status, model, through, terminal, solver, paired=None, layers=None
):
    half = paired is not None
    states = []
    previous = []
    report = {
        "job_id": meta["job_id"],
        "mesh_sha256": meta["binding"]["files_sha256"]["inputs/mesh.json"],
        "frames": [],
        "audit": None,
    }
    for generation in range(1, through + 1 + int(terminal)):
        last = generation > through
        if not last:
            folder = job.with_name(job.name + "-snapshots") / f"generation-{generation}"
            require(read(folder / "job.json") == meta, "unexpected job")
            rec, run = read_snapshot(folder, meta)
            require(rec["generation"] == generation, "wrong generation")
            rec = {
                "generation": generation,
                "checkpoint_sha256": rec["checkpoint_sha256"],
            }
        else:
            require(
                status["state"] in ("succeeded", "failed"), "job has not terminated"
            )
            reader = read_final if status["state"] == "succeeded" else read_failed
            rec, run = reader(job, meta)
        summary, fields = frame(model, run, rec, previous, meta["binding"]["identity"])
        previous = run["geostatic"]["attempts"]
        del run
        if half:
            fields = reflect(fields, layers)
            summary["full_width_from_half"] = paired.equilibrium(
                fields, summary["progress"]
            )
        states.append(fields)
        report["frames"].append(summary)
        if last and rec["generation"] == "final":
            if half:
                report["audit"] = audit_half(job, meta, solver, rec)
            else:
                source = read(HERE / PAIRED / "source.json")
                require(
                    source["job_id"] == meta["job_id"]
                    and source["result_sha256"] == rec["result_sha256"]
                    and source["level_sha256"] == sha(HERE / PAIRED / "level.json")
                    and read(HERE / PAIRED / "level.json")["independent_audit_passed"]
                    is True,
                    "missing full-width audit",
                )
                require(
                    sha(HERE / PAIRED / "independent.json")
                    == read(HERE / PAIRED / "modes.json")["independent_sha256"],
                    "changed paired verification",
                )
                report["audit"] = read(HERE / PAIRED / "independent.json")
                check_stages(report["audit"], 2400)
    return report, states


def compare(a, x, b, y):
    pairs = []
    for i, h in enumerate(a["frames"]):
        for j, f in enumerate(b["frames"]):
            if h["progress"] == f["progress"]:
                pairs.append(
                    {
                        "progress": h["progress"],
                        "indices": [i, j],
                        "same_history": h["accepted"] == f["accepted"]
                        and h["rejected"] == f["rejected"],
                        **delta(x[i], y[j]),
                    }
                )
    require(pairs, "no shared load levels")
    return pairs


def analyze(front, full, through, terminal=False, solver=None):
    require(__debug__ and through >= 1, "assertions and snapshots required")
    front, full = front.resolve(strict=True), full.resolve(strict=True)
    ha, hs, half = inputs(front, True)
    fa, fs, paired = inputs(full, False)
    layers = mapping(half, paired)
    a, x = replay(front, ha, hs, half, through, terminal, solver, paired, layers)
    b, y = replay(full, fa, fs, paired, through, terminal, solver)
    if terminal:
        for job, meta, status in ((front, ha, hs), (full, fa, fs)):
            require(
                original(job) == (meta["binding"], status)
                and sha(job / status["artifact"]) == status["artifact_sha256"],
                "job changed during verification",
            )
    return {
        "half": a,
        "paired": b,
        "common": compare(a, x, b, y),
        "benchmark_verdict": None,
    }


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    for key in ("half", "paired"):
        cli.add_argument(key, type=Path)
    cli.add_argument("--through", type=int, required=True)
    cli.add_argument("--terminal", action="store_true")
    cli.add_argument("--solver", type=Path)
    cli.add_argument("--output", type=Path, default=OUT)
    cli.add_argument("--check", action="store_true")
    args = cli.parse_args()
    data = analyze(args.half, args.paired, args.through, args.terminal, args.solver)
    if args.check:
        require(read(args.output) == data, "changed comparison")
    else:
        with args.output.open("x", encoding="utf8", newline="\n") as stream:
            print(json.dumps(data, indent=2, allow_nan=False), file=stream)
    print(data["common"][-1])
