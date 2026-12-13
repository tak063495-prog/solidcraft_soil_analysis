"""Build the midpoint-only diagnostic from an untouched pinned source archive."""

import argparse
import os
import shutil
import subprocess
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.with_name("2026-12-12-mcc-point-trace")))
from run import EXE, prepare


def build(directory, *, experiment=None):
    crate = prepare(directory)
    if experiment is not None:
        experiment(crate)
    shutil.copyfile(HERE / "partition_probe.rs", crate / "examples/partition_probe.rs")
    target = crate / "target"
    subprocess.run(
        ["cargo", "build", "--locked", "--release", "--examples"],
        cwd=crate,
        env=dict(os.environ, CARGO_TARGET_DIR=str(target)),
        check=True,
    )
    for name in ("partition_probe", "baseline"):
        exe = directory / (name + EXE)
        shutil.copy2(target / "release/examples" / exe.name, exe)
        print(exe)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("directory", type=Path)
    build(p.parse_args().directory.resolve())
