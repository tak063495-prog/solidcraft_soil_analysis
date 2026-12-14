"""Rebuild a diagnostic Griffiths level around an immutable staged-job result."""

import argparse
import json
import shutil
import tempfile
from pathlib import Path

from audit_level import (
    AITKEN,
    COMPENSATED_R500,
    H9,
    LAYERS,
    PRISMS,
    RECHECK_R500,
    REFERENCE,
    RETAIN_R180,
    RETAIN_R300,
    SECANT,
    SECANT_R180,
    SWITCH_R300,
    case_bytes,
    diagnostic_metadata,
    prepare,
    select_level,
    sha,
    source_level,
    summarize,
    two_layer_files,
)
from export_stage_diagnostics import job_data, job_header, require
from retain import retain, verify

SOLVER = "solver/soil-fem-3d.exe"
INPUTS = ("mesh.json", "ground.json", "case.json")
VARIANTS = {
    "aitken": AITKEN,
    "h9": H9,
    "secant": SECANT,
    "secant_r180": SECANT_R180,
    "retain_r180": RETAIN_R180,
    "retain_r300": RETAIN_R300,
    "recheck_r500": RECHECK_R500,
    "switch_r300": SWITCH_R300,
    "compensated_r500": COMPENSATED_R500,
}


def file_in(job, relative):
    path = job / relative
    require(
        path.resolve(strict=True) == path and path.is_file() and not path.is_symlink(),
        "expected an ordinary file in the job: " + relative,
    )
    return path


def original(job):
    for name in ("job.json", "status.json"):
        file_in(job, name)
    binding, status = job_header(job)
    require(
        binding["parent_job_id"] is None
        and binding["checkpoint_interval"] == 8
        and set(binding["files_sha256"]) == {SOLVER, *("inputs/" + n for n in INPUTS)},
        "expected an original slope job saved every eight acceptances",
    )
    for filename, digest in binding["files_sha256"].items():
        require(
            sha(file_in(job, filename)) == digest, "different job file: " + filename
        )
    require(
        binding["identity"]["solver_binary_sha256"] == binding["files_sha256"][SOLVER],
        "different producing solver",
    )
    return binding, status


def stage_inputs(job, root):
    binding, status = original(job)
    prepare(root, 1, REFERENCE)
    actual = (job / "inputs/case.json").read_bytes()
    matched = [
        name
        for name in VARIANTS.values()
        if actual
        == case_bytes((root / source_level(name) / "case.json").read_bytes(), name)
    ]
    require(len(matched) == 1, "expected a single pinned slope variant")
    variant = matched[0]
    # The diagonal comparison intentionally uses the identical secant case.
    # checked_variant regenerates the complete mesh before admitting the job.
    if variant == SECANT:
        for tag, digest in PRISMS.items():
            if binding["files_sha256"]["inputs/mesh.json"] == digest:
                variant = tag
                break
    base = root / source_level(variant)
    sub = root / variant
    sub.mkdir()
    for name in INPUTS:
        shutil.copyfile(job / "inputs" / name, sub / name)
        require(
            sha(sub / name) == binding["files_sha256"]["inputs/" + name],
            "input changed while staging",
        )
    derived = two_layer_files(variant) if variant in LAYERS else {}
    for name in ("parent-quads.json", "reference-map.json"):
        if name in derived:
            (sub / name).write_bytes(derived[name])
        else:
            shutil.copyfile(base / name, sub / name)
    selected = select_level(root, variant)
    receipt = {
        "job_id": status["job_id"],
        "folder": variant,
        **diagnostic_metadata(variant),
        "identity": binding["identity"],
        "binding_sha256": sha(job / "job.json"),
        "files_sha256": selected["files_sha256"],
        "elements": selected["elements"],
        "nodes": selected["nodes"],
    }
    require(original(job)[0] == binding, "input changed after staging")
    return receipt, status


def preflight(job):
    """Check immutable inputs only. A running job never supplies a displacement score."""
    with tempfile.TemporaryDirectory() as d:
        receipt, _ = stage_inputs(job.resolve(strict=True), Path(d) / "series")
    return dict(
        receipt, comparison_measured=False, five_percent_verdict="indeterminate"
    )


def terminal(job, receipt, status, solver):
    require(
        status["state"] == "succeeded" and status["artifact"] == "result.json",
        "full gravity and the hold stage must have completed successfully",
    )
    require(
        sha(solver) == receipt["identity"]["solver_binary_sha256"],
        "use the trusted producing solver",
    )
    for name in ("progress.jsonl", "result.json"):
        file_in(job, name)
    evidence = job_data(job)
    log = evidence["job"]
    require(
        evidence["status"] == "complete"
        and evidence["sha256"] == status["artifact_sha256"]
        and log["id"] == receipt["job_id"]
        and log["inherited"] == 0
        and log["sha256"] == sha(job / "progress.jsonl"),
        "result and job history disagree",
    )
    return {
        "status_sha256": sha(job / "status.json"),
        "progress_sha256": log["sha256"],
        "published_events": log["events"],
        "result_sha256": evidence["sha256"],
    }


def audit(job, solver, destination):
    if not __debug__:
        raise ValueError("enable assertions for mechanics verification")
    job = job.resolve(strict=True)
    solver = solver.resolve(strict=True)
    require(
        not destination.resolve().is_relative_to(job)
        and not destination.is_symlink()
        and not destination.exists(),
        "choose a fresh directory outside the job",
    )
    with tempfile.TemporaryDirectory() as d:
        temp = Path(d)
        root = temp / "series"
        receipt, status = stage_inputs(job, root)
        trace = terminal(job, receipt, status, solver)
        variant = receipt["folder"]
        target = root / variant / "result.json"
        shutil.copyfile(job / "result.json", target)
        require(sha(target) == trace["result_sha256"], "changed result")
        result = summarize(root, variant, solver, temp / "audit")
        require(
            result["files_sha256"]["result.json"] == trace["result_sha256"]
            and result["solver_binary_sha256"]
            == receipt["identity"]["solver_binary_sha256"],
            "audit not bound to the input job",
        )
        compact = temp / "compact"
        retain(temp / "audit", compact)
        verify(compact)
        manifest, new_status = original(job)
        require(
            new_status == status
            and manifest["identity"] == receipt["identity"]
            and sha(job / "job.json") == receipt["binding_sha256"]
            and all(
                sha(file_in(job, name)) == trace[key]
                for name, key in (
                    ("status.json", "status_sha256"),
                    ("progress.jsonl", "progress_sha256"),
                    ("result.json", "result_sha256"),
                )
            ),
            "source changed during audit",
        )
        evidence = {**receipt, **trace, "level_sha256": sha(compact / "level.json")}
        (compact / "source.json").write_text(
            json.dumps(evidence, indent=2) + "\n", encoding="utf8", newline="\n"
        )
        shutil.copytree(compact, destination)
    verify(destination)
    return result


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("job", type=Path)
    mode = cli.add_mutually_exclusive_group(required=True)
    mode.add_argument("--inputs-only", action="store_true")
    mode.add_argument("--output", type=Path)
    cli.add_argument(
        "--solver", type=Path, help="trusted local copy of the original executable"
    )
    args = cli.parse_args()
    if args.inputs_only:
        if args.solver:
            cli.error("the input-only check does not execute the solver")
        print(json.dumps(preflight(args.job), indent=2))
    else:
        if not args.solver:
            cli.error("--solver is required for independent verification")
        result = audit(args.job, args.solver, args.output)
        print(
            result["folder"],
            result["five_percent_verdict"],
            result["displacement_sample_relative_L2_per_depth"],
        )
        raise SystemExit(0 if result["five_percent_verdict"] == "pass" else 1)
