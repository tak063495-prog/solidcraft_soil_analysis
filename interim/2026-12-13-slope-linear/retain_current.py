"""Probe one saved increment with the production switch off and on in a single build."""

import argparse
import hashlib
import shutil
import subprocess
from pathlib import Path

from compare import require
from experiment import ROOT, frozen, replay, sources
from retain import BINARY, NEXT_DIGEST, REFERENCE, entry, execute, inputs

VERSION = "e09966b560fc66a38d39c3f49ad5dc678e022156"
MODES = ("retain", "control")


def driver():
    text = entry(20).decode()
    for old, new in (
        (
            'assert_eq!(mode, "retain");',
            'assert!(matches!(mode, "retain" | "control"));',
        ),
        ("let run = saved.run;", "let mut run = saved.run;"),
        (
            "let settings = &run.case.settings;",
            """assert!(!run.case.settings.geostatic_retain_iterate);
    run.case.settings.geostatic_retain_iterate = mode == "retain";
    run.case.validate()?;
    let settings = &run.case.settings;""",
        ),
        (
            'directory.join("candidate-fields.json")',
            'directory.join(format!("{mode}-fields.json"))',
        ),
    ):
        require(text.count(old) == 1, "unexpected diagnostic driver")
        text = text.replace(old, new)
    return text.encode()


def original_solver():
    code = subprocess.check_output(
        ["git", "cat-file", "blob", VERSION + ":src/stages.rs"], cwd=ROOT
    )
    return hashlib.sha256(code + b"\npub mod trial;\n").hexdigest()


def check(work):
    files = sources(work)
    require(
        replay.sha(work / "mesh.json") == REFERENCE["files_sha256"]["mesh.json"]
        and replay.sha(work / "origin.json") == NEXT_DIGEST
        and files["src/stages.rs"] == original_solver()
        and (work / "src/stages/trial.rs").read_bytes() == driver(),
        "changed production probe",
    )
    return {
        "revision": VERSION,
        "files": files,
        "binary": replay.sha(work / BINARY),
        "checkpoint": NEXT_DIGEST,
    }


def run(work, mesh, archive):
    origin = inputs(work, mesh, archive, 20)
    frozen(work, VERSION)
    (work / "src/stages/trial.rs").write_bytes(driver())
    require(replay.sha(work / "src/stages.rs") == original_solver(), "changed solver")
    shutil.copyfile(mesh, work / "mesh.json")
    shutil.copyfile(origin, work / "origin.json")
    execute(work, check, MODES)


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    for name in ("work", "mesh", "archive"):
        cli.add_argument(name, type=Path)
    args = cli.parse_args()
    run(args.work.resolve(), args.mesh.resolve(), args.archive.resolve())
