"""Bind a completed staged job to a separate report directory without solving it."""

import argparse
import hashlib
import json
import shutil
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
from tools.export_stage_diagnostics import job_data, job_header, require

SOLVER = "solver/soil-fem-3d.exe"
INPUTS = {
    "inputs/mesh.json": "ground/mesh.json",
    "inputs/ground.json": "ground/ground.json",
    "inputs/case.json": "stages.json",
    SOLVER: SOLVER,
}


def digest(path):
    with path.open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def inspect(folder, destination, solver):
    folder = folder.resolve(strict=True)
    require(
        not destination.resolve().is_relative_to(folder),
        "output must be outside the source job",
    )
    binding, status = job_header(folder)
    require(
        status["state"] == "succeeded" and status["artifact"] == "result.json",
        "a successful staged job is required",
    )
    hashes = binding["files_sha256"]
    expected = set(INPUTS)
    if binding["parent_job_id"] is not None:
        expected.add("inputs/checkpoint.json")
    require(set(hashes) == expected, "unexpected job file inventory")
    require(
        digest(solver) == hashes[SOLVER] == binding["identity"]["solver_binary_sha256"],
        "use -SolverPath with a trusted copy of the original solver",
    )
    for name in sorted(expected):
        file = folder / name
        require(
            file.resolve(strict=True).is_relative_to(folder)
            and not file.is_symlink()
            and digest(file) == hashes[name],
            "changed input: " + name,
        )
    return binding, status


def capture(folder, destination):
    require(destination.is_dir(), "missing output directory")
    binding, status = inspect(folder, destination, destination / SOLVER)
    for original, copy in INPUTS.items():
        require(
            digest(destination / copy) == binding["files_sha256"][original],
            "changed copy: " + copy,
        )
    result = folder / "result.json"
    require(
        result.resolve(strict=True).is_relative_to(folder.resolve())
        and not result.is_symlink(),
        "unexpected result path",
    )
    history = job_data(folder)
    require(
        history["job"]["id"] == status["job_id"]
        and history["status"] == "complete"
        and history["sha256"] == status["artifact_sha256"],
        "different job result",
    )
    target = destination / "stage-results.json"
    receipt = destination / "job-source.json"
    require(not receipt.exists(), "receipt exists")
    with result.open("rb") as inp, target.open("xb") as out:
        shutil.copyfileobj(inp, out, 1024 * 1024)
    require(
        digest(target) == history["sha256"]
        and job_header(folder) == (binding, status)
        and digest(folder / "progress.jsonl") == history["job"]["sha256"],
        "source changed during import",
    )
    record = {
        "schema": "soil-fem-stages-job-import/1",
        "job_id": status["job_id"],
        "parent_job_id": binding["parent_job_id"],
        "inherited_attempts": history["job"]["inherited"],
        "progress_events": history["job"]["events"],
        "progress_sha256": history["job"]["sha256"],
        "result_sha256": history["sha256"],
        "files_sha256": binding["files_sha256"],
    }
    with receipt.open("x", encoding="utf8", newline="\n") as stream:
        print(json.dumps(record, indent=2, allow_nan=False), file=stream)
    return record


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("job", type=Path)
    parser.add_argument("destination", type=Path)
    parser.add_argument("--check", type=Path, metavar="SOLVER")
    args = parser.parse_args()
    if args.check:
        inspect(args.job, args.destination, args.check)
    else:
        print("Imported staged job", capture(args.job, args.destination)["job_id"])
