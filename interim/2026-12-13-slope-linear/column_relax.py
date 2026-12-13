"""Compare four coordinate sweeps outside the original GMRES solve."""

import argparse
import json
import shutil
import subprocess
from pathlib import Path

import numpy as np
from compare import load, require
from experiment import HERE, ROOT, replay
from late_linear import read_system
from recheck_audit import write
from third_path_audit import check_vector

PROGRAM = HERE / "column_relax.rs"


def source(work, step):
    summary = load(HERE / "third-evidence/summary.json")
    match = next(s for s in summary["snapshots"] if s["iteration"] == step)
    a = work / "third.bin"
    b = work / f"step-{step}.bin"
    require(
        replay.sha(a) == summary["matrix_rhs_sha256"]
        and replay.sha(b) == match["solution_sha256"],
        "different input",
    )
    return a, b


def run(work, original, step):
    a, x = source(original, step)
    require(
        work.is_relative_to((ROOT / "runs").resolve())
        and not work.exists()
        and not work.is_relative_to(original),
        "fresh destination outside original",
    )
    work.mkdir()
    shutil.copyfile(a, work / "system.bin")
    shutil.copyfile(x, work / "candidate.bin")
    before = replay.sha(PROGRAM)
    subprocess.run(
        ["rustc", "--edition=2024", "-O", PROGRAM, "-o", "coordinate.exe"],
        cwd=work,
        check=True,
    )
    require(before == replay.sha(PROGRAM), "source changed")
    binding = {"source": before, "binary": replay.sha(work / "coordinate.exe")}
    (work / "binding.json").write_text(json.dumps(binding), encoding="utf8")
    with (work / "summary.csv").open("xb") as f:
        subprocess.run([work / "coordinate.exe"], stdout=f, cwd=work, check=True)


def verify(work, original, step):
    a, x = source(original, step)
    binding = load(work / "binding.json")
    require(
        replay.sha(a) == replay.sha(work / "system.bin")
        and replay.sha(x) == replay.sha(work / "candidate.bin")
        and binding
        == {
            "source": replay.sha(PROGRAM),
            "binary": replay.sha(work / "coordinate.exe"),
        },
        "changed coordinate test",
    )
    matrix, b = read_system(a.read_bytes())
    raw = (work / "summary.csv").read_bytes()
    lines = raw.splitlines()
    require(len(lines) == 5 and raw.endswith(b"\n"), "incomplete sweeps")
    samples = []
    previous = np.fromfile(x, dtype="<f8")
    for index, row in enumerate(lines):
        iteration, changed, d, c = row.split(b",")
        y = np.fromfile(work / f"sweep-{index}.bin", dtype="<f8") if index else previous
        require(
            index == int(iteration)
            and y.shape == b.shape
            and int(changed) == np.count_nonzero(y != previous),
            "inconsistent vector update",
        )
        result = check_vector(matrix, b, y, float(d), float(c))
        samples.append(
            {
                "sweep": index,
                "changed": int(changed),
                "measured": float(d),
                "compensated": float(c),
                **result,
            }
        )
        previous = y
    return {
        **binding,
        "iteration": step,
        "matrix_rhs_sha256": replay.sha(a),
        "samples": samples,
    }


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    for key in ("original", "work", "output"):
        cli.add_argument(key, type=Path)
    cli.add_argument("--check", action="store_true")
    cli.add_argument("--step", type=int, choices=(1501, 3000), default=3000)
    args = cli.parse_args()
    original = args.original.resolve()
    work = args.work.resolve()
    if not args.check:
        run(work, original, args.step)
    data = verify(work, original, args.step)
    write(
        args.output,
        (json.dumps(data, allow_nan=False, indent=2) + "\n").encode(),
        args.check,
    )
    for row in data["samples"]:
        print(row["sweep"], row["changed"], row["measured"], row["compensated"])
