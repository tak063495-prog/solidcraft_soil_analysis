"""Build a pristine baseline and the midpoint probe outside the production crate."""

import argparse
from io import BytesIO
from pathlib import Path
import os
import shutil
import subprocess
import sys
from zipfile import ZipFile

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
BASE = "e1c1255a0e70e6cea4682ad7f1ce317262901daf"
EXE = ".exe" if os.name == "nt" else ""


def prepare(folder):
    source = folder / "crate"
    archive = subprocess.check_output(
        [
            "git",
            "archive",
            "--format=zip",
            BASE,
            "Cargo.toml",
            "Cargo.lock",
            "rust-toolchain.toml",
            "src",
            "tests/mcc_midpoint.rs",
            "tests/mcc_sensitivity.rs",
            "tests/mcc_split.rs",
            "examples/*.json",
        ],
        cwd=ROOT,
    )
    folder.mkdir(parents=True, exist_ok=False)
    with ZipFile(BytesIO(archive)) as files:
        files.extractall(source)
    shutil.copyfile(HERE / "baseline.rs", source / "examples/baseline.rs")
    return source


def instrument(source):
    # Original mcc.rs uses CRLF, the portable diff uses LF.
    p = source / "src/mcc.rs"
    p.write_bytes(p.read_bytes().replace(b"\r\n", b"\n"))
    subprocess.run(
        [
            "git",
            "apply",
            "--whitespace=error",
            "--directory=" + source.relative_to(ROOT).as_posix(),
            str(HERE / "trace.patch"),
        ],
        cwd=ROOT,
        check=True,
    )


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("name", help="new directory name inside runs/")
    parser.add_argument("--prepare-only", action="store_true")
    args = parser.parse_args()
    if not args.name or args.name in (".", "..") or Path(args.name).name != args.name:
        parser.error("expected one directory name")
    folder = ROOT / "runs" / args.name
    source = prepare(folder)
    env = dict(os.environ, CARGO_TARGET_DIR=str(source / "target"))

    def build(name):
        subprocess.run(
            ["cargo", "build", "--release", "--locked", "--example", name],
            cwd=source,
            env=env,
            check=True,
        )
        return source / "target/release/examples" / (name + EXE)

    if not args.prepare_only:
        baseline = folder / ("original" + EXE)
        shutil.copyfile(build("baseline"), baseline)
        baseline.chmod(0o755)
    instrument(source)
    if not args.prepare_only:
        exe = build("mcc_midpoint_trace")
        subprocess.run(
            [
                sys.executable,
                HERE / "replay.py",
                exe,
                folder / "analysis",
                "--baseline",
                baseline,
            ],
            check=True,
        )


if __name__ == "__main__":
    main()
