"""Reproduce and audit the paired JOINT point and tangent experiment."""

import argparse
import hashlib
import json
import os
from pathlib import Path
import re
import shutil
import statistics
import subprocess

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
SOURCE = ("joint_law.rs", "joint_semismooth.rs")
FILES = ("comparison.json", "session2.json", "session3.json")
CASES = [(path, n) for path in ("cycle", "closed", "open") for n in (1, 8, 32)]
MEASUREMENT = "compare_joint_kernel"
EXPECTED = "0eb74116842b6e71d6416574241a99e3ac8903f7507194880f7e4f63f8c9dd32"


def require(condition, reason):
    if not condition:
        raise ValueError(reason)


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def read(path):
    return json.loads(path.read_bytes())


def save(path, data):
    with path.open("x", encoding="utf8", newline="\n") as f:
        print(json.dumps(data, indent=2, allow_nan=False), file=f)


def example(work):
    return (
        work
        / "target/release/examples"
        / (MEASUREMENT + (".exe" if os.name == "nt" else ""))
    )


def build(work, previous, candidate):
    require(
        work.is_relative_to((ROOT / "runs").resolve())
        and not os.getenv("CARGO_TARGET_DIR"),
        "use a private runs directory",
    )
    work.mkdir(parents=True)
    for path in ["Cargo.toml", "Cargo.lock", "rust-toolchain.toml"]:
        shutil.copyfile(candidate / path, work / path)
    shutil.copytree(candidate / "src", work / "src")
    dest = work / "examples/previous"
    dest.mkdir(parents=True)
    for f in SOURCE:
        shutil.copyfile(previous / "src" / f, dest / f)
    shutil.copyfile(HERE / "compare.rs", work / "examples" / (MEASUREMENT + ".rs"))
    subprocess.run(
        [
            "cargo",
            "build",
            "--offline",
            "--release",
            "--locked",
            "--example",
            MEASUREMENT,
        ],
        check=True,
        cwd=work,
    )
    exe = example(work)
    for name in FILES:
        with (work / name).open("xb") as f:
            subprocess.run([exe], stdout=f, check=True)


def summarize(sessions):
    require(len(sessions) == 3, "three sessions required")
    checked = sessions[0]["checked"]
    require(
        checked["digest"] == EXPECTED
        and len(checked["states"]) == 3
        and all(type(n) is int and n > 0 for n in checked["states"])
        and checked["trials"] == sum(checked["states"]) == 28800,
        "incomplete point tests",
    )
    require(
        len(checked["transitions"]) == 3
        and all(
            len(row) == 3 and all(type(v) is int and v > 0 for v in row)
            for row in checked["transitions"]
        ),
        "branch coverage",
    )
    require(sum(map(sum, checked["transitions"])) == 28800 - 36, "incomplete histories")
    for state, outgoing, incoming in zip(
        checked["states"],
        checked["transitions"],
        zip(*checked["transitions"], strict=True),
        strict=True,
    ):
        require(
            state >= max(sum(outgoing), sum(incoming)), "inconsistent transition counts"
        )
    buckets = {k: [] for k in CASES}
    for trial in sessions:
        require(trial["checked"] == checked, "point or tangent digest changed")
        require(len(trial["timings"]) == len(CASES), "missing measurement")
        for row, key in zip(trial["timings"], CASES, strict=True):
            count = 120000 if key[1] == 1 else 24000
            require(
                (row["path"], row["count"]) == key and row["iterations"] == count,
                "changed benchmark",
            )
            values = row["paired_ns"]
            require(len(values) == 8, "missing pair")
            for left, right in values:
                require(
                    type(left) is type(right) is int and min(left, right) > 0,
                    "bad time",
                )
                buckets[key].append(left / right)
    results = []
    for (name, n), values in buckets.items():
        results.append(
            dict(
                path=name,
                substeps=n,
                pairs=len(values),
                faster=sum(v > 1 for v in values),
                median_ratio=statistics.median(values),
                min_ratio=min(values),
                max_ratio=max(values),
            )
        )
    return dict(checked=checked, timing=results)


def collect(work):
    src = work / "examples" / (MEASUREMENT + ".rs")
    require(sha(src) == sha(HERE / "compare.rs"), "changed benchmark source")
    sessions = [read(work / name) for name in FILES]
    sources = {
        f"{folder}/{file}": sha(work / folder / file)
        for folder in ("src", "examples/previous")
        for file in SOURCE
    }
    return dict(
        driver_sha256=sha(src),
        binary_sha256=sha(example(work)),
        source_sha256=sources,
        measurements=sessions,
        summary=summarize(sessions),
    )


def verify(saved):
    require(saved["driver_sha256"] == sha(HERE / "compare.rs"), "wrong driver")
    require(
        all(
            re.fullmatch("[0-9a-f]{64}", v)
            for v in [saved["binary_sha256"], *saved["source_sha256"].values()]
        ),
        "invalid binary or source digest",
    )
    require(
        summarize(saved["measurements"]) == saved["summary"],
        "mismatch against raw observations",
    )
    require(
        all(
            saved["source_sha256"]["src/" + file]
            != saved["source_sha256"]["examples/previous/" + file]
            for file in SOURCE
        ),
        "no update",
    )
    return saved["summary"]["checked"]


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--work", type=Path)
    cli.add_argument("--build", type=Path, nargs=2, metavar=("PREVIOUS", "CANDIDATE"))
    args = cli.parse_args()
    if args.build:
        if not args.work:
            cli.error("--build needs a new --work directory")
        build(args.work.resolve(), *args.build)
    if args.work:
        data = collect(args.work)
        save(args.work / "measurements-point.json", data)
        require(
            verify(data) == verify(read(HERE / "timings.json")), "point result changed"
        )
    else:
        data = read(HERE / "timings.json")
    print(verify(data))
    for row in data["summary"]["timing"]:
        print(
            row["path"], row["substeps"], round(row["median_ratio"], 3), row["faster"]
        )
