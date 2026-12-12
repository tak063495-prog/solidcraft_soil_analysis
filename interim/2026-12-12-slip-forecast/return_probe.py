"""Portable setup of the P21 C-01 probe, in a fresh ignored directory only."""

import argparse
import os
from pathlib import Path
import shutil
import subprocess
import sys

ROOT = Path(__file__).resolve().parents[2]


def source(n):
    (path,) = (ROOT / "interim").glob(f"2026-11-*-remaining-p{n}")
    return path


def prepare(work):
    if Path.cwd().resolve() != ROOT or not work.resolve().is_relative_to(
        (ROOT / "runs").resolve()
    ):
        raise ValueError("run at project root with a new runs/ subdirectory")
    work.mkdir(parents=True, exist_ok=False)
    probe = work / "probe"
    tracked = subprocess.check_output(
        [
            "git",
            "ls-files",
            "-z",
            "--",
            "Cargo.toml",
            "Cargo.lock",
            "rust-toolchain.toml",
            "src",
            "examples",
        ]
    )
    for name in tracked.decode("utf8").split("\0"):
        if not name:
            continue
        path = probe / name
        path.parent.mkdir(parents=True, exist_ok=True)
        shutil.copyfile(ROOT / name, path)
    for n, old, new in [
        (5, "nc_point.rs", "p5_point.rs"),
        (4, "nc_homogeneous.rs", "p5_homogeneous.rs"),
    ]:
        shutil.copyfile(source(n) / old, probe / "examples" / new)
    subprocess.run(
        [
            "git",
            "apply",
            "--directory=" + probe.relative_to(ROOT).as_posix(),
            "-p1",
            source(5) / "observe.patch",
        ],
        check=True,
    )
    for n in [6, 7, 8, 9, 10, 11, *range(14, 22)]:
        if n == 7:
            shutil.copyfile(
                ROOT / "src/stages_joint_path_error.rs",
                probe / "src/stages_joint_path_error.rs",
            )
        script = {7: "prepare.py", 8: "prepare_contact.py"}.get(n, "instrument.py")
        subprocess.run([sys.executable, source(n) / script, probe], check=True)
        if n == 14:
            shutil.copyfile(source(n) / "local_lu.rs", probe / "examples/local_lu.rs")
        if n == 16:
            subprocess.run(
                [sys.executable, source(n) / "nc_instrument.py", probe], check=True
            )
    if not (probe / "examples/c01_methods.rs").is_file():
        raise ValueError("missing C-01 example")
    subprocess.run(
        [sys.executable, source(21) / "tangent.py", "prepare", work / "operators.npz"],
        check=True,
    )


def replay(work, levels):
    for n in levels:
        if (work / f"original-{n}").exists():
            raise FileExistsError(n)
    if os.environ.get("CARGO_TARGET_DIR"):
        raise ValueError("unset CARGO_TARGET_DIR for isolated build")
    subprocess.run(
        [
            "cargo",
            "build",
            "--release",
            "--locked",
            "--offline",
            "--example",
            "c01_methods",
        ],
        cwd=work / "probe",
        check=True,
    )
    for n in levels:
        print("starting", n, flush=True)
        subprocess.run(
            [sys.executable, source(21) / "contact_run.py", work, "original", str(n)],
            check=True,
        )
        print("verified", n, flush=True)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("assertions required")
    cli = argparse.ArgumentParser()
    cli.add_argument("operation", choices=("prepare", "replay"))
    cli.add_argument("work", type=Path)
    cli.add_argument(
        "--level",
        type=int,
        choices=(256, 512, 1024),
        help="replay one fresh level, preserving the original P21 checks",
    )
    args = cli.parse_args()
    path = args.work.resolve()
    if args.operation == "prepare":
        if args.level is not None:
            cli.error("--level only applies to replay")
        prepare(path)
    else:
        replay(path, [args.level] if args.level else [256, 512, 1024])
