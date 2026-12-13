"""Test the public library on the captured 19,320-DOF system without continuing any job."""

import argparse
import gzip
import json
import shutil
import subprocess
from pathlib import Path

import numpy as np
from compare import load, require
from experiment import HERE, ROOT, replay
from late_linear import assess, read_system
from recheck_audit import write
from refine_restart import DIGEST

PROGRAM = HERE / "check_compensated.rs"


def run(target, source, work):
    require(
        not work.exists()
        and work.is_relative_to((ROOT / "runs").resolve())
        and not work.is_relative_to(source),
        "fresh folder outside probe",
    )
    require(replay.sha(source / "tenth.bin") == DIGEST, "wrong matrix")
    deps = target / "release/deps"
    (library,) = deps.glob("libsoil_fem_3d-*.rlib")
    binding = {"library": replay.sha(library), "driver": replay.sha(PROGRAM)}
    work.mkdir()
    shutil.copyfile(source / "tenth.bin", work / "tenth.bin")
    require(replay.sha(work / "tenth.bin") == DIGEST, "matrix copy changed")
    subprocess.run(
        [
            "rustc",
            "--edition=2024",
            "-O",
            "-L",
            "dependency=" + str(deps),
            "--extern",
            "soil_fem_3d=" + str(library),
            PROGRAM,
            "-o",
            "test.exe",
        ],
        cwd=work,
        check=True,
    )
    binding["executable"] = replay.sha(work / "test.exe")
    (work / "binding.json").write_text(json.dumps(binding), encoding="utf8")
    subprocess.run([work / "test.exe"], cwd=work, check=True)


def verify(target, work):
    binding = load(work / "binding.json")
    (library,) = (target / "release/deps").glob("libsoil_fem_3d-*.rlib")
    require(
        binding
        == {
            "library": replay.sha(library),
            "driver": replay.sha(PROGRAM),
            "executable": replay.sha(work / "test.exe"),
        }
        and replay.sha(work / "tenth.bin") == DIGEST,
        "changed library, driver, binary or input",
    )
    baseline = HERE / "refine-evidence"
    reference = load(baseline / "summary.json")
    expected = gzip.decompress((baseline / "samples.csv.gz").read_bytes())
    raw = (work / "samples.csv").read_bytes()
    require(
        raw == expected and reference["matrix_rhs_sha256"] == DIGEST,
        "different true residual history",
    )
    a, b = read_system((work / "tenth.bin").read_bytes())
    x = np.fromfile(work / "correction.bin", dtype="<f8")
    actual, _ = assess(a, b, x)
    require(
        actual == reference["control"] and actual["within_1e-10"],
        "different correction",
    )
    return {
        **binding,
        "matrix_rhs_sha256": DIGEST,
        "true_residual_checks": len(raw.splitlines()),
        "iterations": reference["iterations"],
        "verification": actual,
    }


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    for name in ("target", "source", "work", "output"):
        cli.add_argument(name, type=Path)
    cli.add_argument("--check", action="store_true")
    args = cli.parse_args()
    target, work = args.target.resolve(), args.work.resolve()
    if not args.check:
        run(target, args.source.resolve(), work)
    result = verify(target, work)
    write(
        args.output,
        (json.dumps(result, indent=2, allow_nan=False) + "\n").encode(),
        args.check,
    )
    print(result)
