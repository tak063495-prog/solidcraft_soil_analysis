"""Build an isolated r500 continuation. The standard checkpoint implementation is unchanged."""

import argparse
import shutil
import subprocess
from pathlib import Path

import late_switch
from column_probe import inject
from compare import require
from experiment import HERE, ROOT, frozen, replay, sources
from retain import BINARY, execute
from wider import VERSION

ORIGIN = late_switch.FAILED
INPUTS = {
    k: late_switch.REFERENCE["files_sha256"][k]
    for k in ("case.json", "mesh.json", "ground.json")
} | {"incomplete.json": ORIGIN}


def code():
    original = subprocess.check_output(
        ["git", "cat-file", "blob", VERSION + ":src/stages.rs"], cwd=ROOT
    ).decode()
    start = "    let mut report = if let Some(mut saved) = previous {"
    stages = inject(
        original,
        start,
        """    let previous = match previous {
        None => Some(trial::origin(model)?),
        value => value,
    };
"""
        + start,
    )
    site = "        let trial = if let Some(prediction) = report.predict_displacement(next)? {"
    stages = inject(
        stages,
        site,
        site
        + """
            let prediction = trial::prediction(model, &report, &target, &settings, prediction)?;""",
    )
    return {
        "src/stages.rs": (stages + "\npub mod trial;\n").encode(),
        "src/stages/trial.rs": (HERE / "bridge.rs.inc").read_bytes(),
    }


def check(folder):
    require(
        all((folder / k).read_bytes() == v for k, v in code().items()),
        "different branch solver",
    )
    for name, digest in INPUTS.items():
        require(replay.sha(folder / name) == digest, "changed branch input: " + name)
    return {
        "revision": VERSION,
        "binary": replay.sha(folder / BINARY),
        "files": sources(folder),
        "parent_job": late_switch.REFERENCE["job_id"],
        "inputs": INPUTS,
    }


def prepare(job, folder):
    require(
        folder.is_relative_to((ROOT / "runs").resolve())
        and not folder.exists()
        and not folder.is_relative_to(job),
        "new directory outside the original run",
    )
    late_switch.validate(job)
    frozen(folder, VERSION)
    for path, data in code().items():
        (folder / path).write_bytes(data)
    for name in INPUTS:
        shutil.copyfile(
            job / name if name == "incomplete.json" else job / "inputs" / name,
            folder / name,
        )
    execute(folder, check, ())


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("job", type=Path)
    cli.add_argument("folder", type=Path)
    args = cli.parse_args()
    prepare(args.job.resolve(), args.folder.resolve())
