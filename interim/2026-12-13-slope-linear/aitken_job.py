"""Prepare a fresh full-path h7 run changing only the Aitken switch."""

import argparse
import subprocess
import sys
import tempfile
from pathlib import Path

import aitken
from aitken_live import LIVE, verify
from compare import canonical, load, require
from experiment import REFERENCE, ROOT, replay

sys.path.insert(0, str(ROOT / "tools"))
from export_stage_diagnostics import job_header

INTERVAL = 8


def enabled(case):
    require(replay.sha(REFERENCE) == aitken.PINS["record"], "changed reference")
    expected = load(REFERENCE)["settings"]
    require(canonical(case["settings"]) == canonical(expected), "unexpected controls")
    return case | {"settings": expected | {"geostatic_aitken": True}}


def validate(folder, origin, solver):
    binding, status = job_header(folder)
    inputs = [
        "inputs/case.json",
        "inputs/ground.json",
        "inputs/mesh.json",
        "solver/" + solver.name,
    ]
    require(
        binding["files_sha256"] == {name: replay.sha(folder / name) for name in inputs},
        "job files changed",
    )
    identity = binding["identity"]
    original = load(REFERENCE)
    require(
        binding["parent_job_id"] is None and binding["checkpoint_interval"] == INTERVAL,
        "expected an independent run with regular saves",
    )
    require(
        all(
            identity[k] == original["provenance"][k]
            for k in ("mesh_sha256", "ground_sha256")
        )
        and identity["case_sha256"] != original["provenance"]["case_sha256"],
        "unexpected job identity",
    )
    require(
        replay.sha(origin / "case.json") == original["files_sha256"]["case.json"]
        and canonical(load(folder / "inputs/case.json"))
        == canonical(enabled(load(origin / "case.json"))),
        "case differs beyond the switch",
    )
    for name in ("mesh.json", "ground.json"):
        require(
            replay.sha(folder / "inputs" / name) == original["files_sha256"][name],
            "changed " + name,
        )
    copied = folder / "solver" / solver.name
    require(
        replay.sha(copied) == identity["solver_binary_sha256"] == replay.sha(solver),
        "binary mismatch",
    )
    return status["job_id"]


def prepare(folder, origin, solver):
    runs = (ROOT / "runs").resolve()
    require(
        folder.is_relative_to(runs) and not folder.exists(),
        "choose a new job under runs/",
    )
    require(verify(LIVE) == load(LIVE / "summary.json"), "failed h7 verification")
    replay.inputs(origin, REFERENCE)
    with tempfile.TemporaryDirectory() as tmp:
        case = Path(tmp) / "case.json"
        case.write_bytes(canonical(enabled(load(origin / "case.json"))) + b"\n")
        subprocess.run(
            [
                solver,
                "prepare-durable-stages-job",
                origin / "mesh.json",
                origin / "ground.json",
                case,
                str(INTERVAL),
                folder,
            ],
            check=True,
        )
    return validate(folder, origin, solver)


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("folder", type=Path)
    cli.add_argument("origin", type=Path)
    cli.add_argument("solver", type=Path)
    cli.add_argument("--check", action="store_true")
    args = cli.parse_args()
    check = validate if args.check else prepare
    print(check(args.folder.resolve(), args.origin.resolve(), args.solver.resolve()))
