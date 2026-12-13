"""Capture the tangent before the third solve on the 4072/4096 trial; do not solve it."""

import argparse
import shutil
import subprocess
from pathlib import Path

import late_switch
import wider
from compare import require
from experiment import HERE, ROOT, frozen, replay, sources
from retain import BINARY, execute


def capture():
    linear = subprocess.check_output(
        ["git", "cat-file", "blob", wider.VERSION + ":src/linalg.rs"], cwd=ROOT
    ).decode()
    site = "    gmres_ilu0_with_cancel(matrix, rhs, tolerance, options, || false)"
    require(linear.count(site) == 1, "unexpected GMRES entry")
    part = (
        (HERE / "late_matrix.rs.inc")
        .read_text(encoding="utf8")
        .split("    let mut log =")[0]
    )
    for before, after in (
        ("count < 10", "count < 3"),
        ("count == 10", "count == 3"),
        ("tenth.bin", "third.bin"),
    ):
        require(part.count(before) == 1, "unexpected instrumentation")
        part = part.replace(before, after)
    part += """
    assert_eq!(count,3);
    std::io::stdout().flush().unwrap();
    std::process::exit(0)"""
    return linear.replace(site, part).encode()


def check(work):
    require(
        (work / "src/linalg.rs").read_bytes() == capture()
        and (work / "src/stages.rs").read_bytes() == wider.solver()
        and (work / "src/stages/trial.rs").read_bytes() == wider.driver()
        and replay.sha(work / "mesh.json")
        == late_switch.REFERENCE["files_sha256"]["mesh.json"]
        and replay.sha(work / "incomplete.json") == late_switch.FAILED,
        "modified system extractor",
    )
    return {
        "revision": wider.VERSION,
        "binary": replay.sha(work / BINARY),
        "files": sources(work),
        "input": late_switch.FAILED,
    }


def run(work, job):
    require(
        work.is_relative_to((ROOT / "runs").resolve())
        and not work.exists()
        and not work.is_relative_to(job),
        "expected a new directory outside the failed job",
    )
    late_switch.validate(job)
    linear = capture()
    frozen(work, wider.VERSION)
    (work / "src/stages/trial.rs").write_bytes(wider.driver())
    (work / "src/stages.rs").write_bytes(wider.solver())
    (work / "src/linalg.rs").write_bytes(linear)
    shutil.copyfile(job / "inputs/mesh.json", work / "mesh.json")
    shutil.copyfile(job / "incomplete.json", work / "incomplete.json")
    execute(work, check, (wider.MODE,))


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("work", type=Path)
    cli.add_argument("job", type=Path)
    args = cli.parse_args()
    run(args.work.resolve(), args.job.resolve())
