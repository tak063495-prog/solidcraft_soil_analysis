"""Rebuild an isolated old/new comparison and check every point before timing."""

from pathlib import Path
import argparse
import hashlib
import json
import math
import shutil
import statistics
import subprocess

ROOT = Path.cwd()
HERE = Path(__file__).resolve().parent
BASE = "da00f056258230e45f05ddf608de29edc617f216"
ORIGINAL = "555d8abb59e07ed75bf02e2e51df89f3d83f1e307595ca32ea91b8f3d016fc6a"


def sha(p):
    return hashlib.sha256(p.read_bytes()).hexdigest()


def assemble(folder):
    old = subprocess.check_output(["git", "show", BASE + ":src/mc.rs"], cwd=ROOT)
    if hashlib.sha256(old).hexdigest() != ORIGINAL:
        raise ValueError("unrecognized MC baseline source")
    for name in ["Cargo.lock", "Cargo.toml"]:
        shutil.copyfile(ROOT / name, folder / name)
    shutil.copytree(ROOT / "src", folder / "src")
    # This temporary library is never installed.
    (folder / "src/mc_original.rs").write_bytes(old)
    with (folder / "src/lib.rs").open("a", encoding="utf8", newline="\n") as f:
        print("\npub mod mc_original;", file=f)
    (folder / "examples").mkdir()
    shutil.copyfile(HERE / "compare_mc.rs", folder / "examples/compare_mc.rs")


def retain(folder, lines, result, output):
    if (
        sha(folder / "src/mc_original.rs") != ORIGINAL
        or sha(folder / "src/mc.rs") == ORIGINAL
    ):
        raise ValueError(
            "expected distinct source modules and frozen reference implementation"
        )
    if sha(folder / "examples/compare_mc.rs") != sha(HERE / "compare_mc.rs"):
        raise ValueError("benchmark implementation changed")
    rows = [json.loads(line) for line in lines if line.strip().startswith("{")]
    if [r["mode"] for r in rows] != ["regular", "transition"]:
        raise ValueError("missing or duplicated benchmark result")
    for row in rows:
        if (
            row["points"] != 32400
            or row["input_sha256"] != sha(result)
            or row["all_updates_and_tangent_bits_equal"] is not True
            or row["errors"] != 0
            or not 0 < row["plastic"] < row["points"]
        ):
            raise ValueError("incomplete point comparison")
        for key in ("before_seconds", "after_seconds"):
            if len(row[key]) != 4 or not all(
                math.isfinite(t) and t > 0 for t in row[key]
            ):
                raise ValueError("expected four positive timings")
        row["ratio_of_medians"] = statistics.median(
            row["before_seconds"]
        ) / statistics.median(row["after_seconds"])
    info = dict(
        schema="mc-partition-tangent-comparison/1",
        base_commit=BASE,
        original_sha256=ORIGINAL,
        updated_sha256=sha(folder / "src/mc.rs"),
        benchmark_sha256=sha(HERE / "compare_mc.rs"),
        comparisons=rows,
    )
    with output.open("x", encoding="utf8", newline="\n") as f:
        print(json.dumps(info, indent=2, allow_nan=False), file=f)
    return info


def benchmark(folder, result):
    run = json.loads(result.read_bytes())
    if (
        not run["complete"]
        or not run["geostatic"]["complete"]
        or run["geostatic"]["progress"] != 1
        or len(run["frames"]) != 2
    ):
        raise ValueError("expected full Griffiths xy1 result")
    del run
    folder.mkdir(parents=True, exist_ok=False)
    assemble(folder)
    before = sha(result)
    log = subprocess.check_output(
        [
            "cargo",
            "run",
            "--release",
            "--locked",
            "--offline",
            "--example",
            "compare_mc",
            "--",
            str(result.resolve()),
        ],
        cwd=folder,
        text=True,
    )
    if sha(result) != before:
        raise ValueError("result changed")
    return retain(folder, log.splitlines(), result, folder / "timings.json")


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("result", type=Path)
    cli.add_argument("new_directory", type=Path)
    args = cli.parse_args()
    print(benchmark(args.new_directory, args.result))
