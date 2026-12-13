"""Build an isolated fixed-count midpoint probe with a stricter stopping test."""

import argparse
import os
import subprocess
from pathlib import Path

from batch import require
from build import prepare
from run import instrument

ORIGINAL = "let converged = norm < 1e-12;"
ALTERNATIVE = "let converged = norm < 1e-14;"


def prepare_probe(work):
    crate = prepare(work)
    instrument(crate)
    path = crate / "src/mcc_midpoint.rs"
    raw = path.read_bytes()
    require(raw.count(ORIGINAL.encode()) == 1, "changed trace stopping criterion")
    path.write_bytes(raw.replace(ORIGINAL.encode(), ALTERNATIVE.encode()))
    return crate


def build(work):
    crate = prepare_probe(work)
    subprocess.run(
        [
            "cargo",
            "build",
            "--locked",
            "--release",
            "--example",
            "mcc_midpoint_trace",
            "--example",
            "baseline",
        ],
        cwd=crate,
        check=True,
        env=dict(os.environ, CARGO_TARGET_DIR=str(crate / "target")),
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("work", type=Path)
    build(parser.parse_args().work.resolve())
