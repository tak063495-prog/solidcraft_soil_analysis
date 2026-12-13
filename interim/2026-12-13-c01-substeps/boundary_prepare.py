"""Reconstruct the isolated candidate from a pinned local Git snapshot."""

import argparse
import io
import subprocess
import tarfile
from pathlib import Path

from boundary_options import CANDIDATE, digest
from uniform import HERE, ROOT, require, sha

REVISION = "0071e5652b3f739f396ddd947fb0fd755933d91c"
PATCH = HERE / "boundary-options.patch"
DELTA = "c58e517f3031544ccfa82d1ae75fe909c6eef707b393e6eb8967973728ab8219"
FIXTURES = (
    "tests/joint_path_error.rs",
    "tests/stage_control.rs",
    "tests/fixtures/linear-refinement",
    "interim/2026-11-22-impl-linear-solver/refined-terminal.jsonl",
    "interim/2026-10-30-Root635-full-audits-slope-reference/slope/coarse-field-FAILED.json",
    "interim/2026-10-30-async-UI-and-independent-SRM-bound/slope/material-half1200/field-acceptance-FAILED.json",
    *(
        f"interim/2026-10-30-Root635-CI-and-refinement-controls/slope/{name}/field-acceptance-FAILED.json"
        for name in ("xy1-ny1", "xy1-ny2", "xy1-ny1-global64")
    ),
)


def prepare(destination):
    target = destination.resolve()
    runs = (ROOT / "runs").resolve()
    require(
        runs.parent == ROOT
        and runs.name == "runs"
        and target != runs
        and target.is_relative_to(runs),
        "create a new subdirectory under runs/",
    )
    require(sha(PATCH) == DELTA, "unexpected candidate patch")
    content = subprocess.check_output(
        [
            "git",
            "archive",
            "--format=tar",
            REVISION,
            "Cargo.toml",
            "Cargo.lock",
            "rust-toolchain.toml",
            "src",
            "examples",
            *FIXTURES,
        ],
        cwd=ROOT,
    )
    target.mkdir(parents=True)
    with tarfile.open(fileobj=io.BytesIO(content), mode="r:") as archive:
        archive.extractall(target, filter="data")
    args = [
        "git",
        "apply",
        "--whitespace=error",
        f"--directory={target.relative_to(ROOT).as_posix()}",
    ]
    for flags in (["--check"], []):
        subprocess.run([*args, *flags, str(PATCH)], check=True, cwd=ROOT)
    require(digest(target) == CANDIDATE, "unexpected candidate input hash")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("destination", type=Path)
    prepare(parser.parse_args().destination)
