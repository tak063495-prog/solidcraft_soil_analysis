"""Build a local diagnostic and replay a single failed xy2 geostatic trial."""

import argparse
import hashlib
import json
import shutil
import subprocess
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[2]
MODES = ("h7", "h9", "h8")


def sha(path):
    with path.open("rb") as f:
        return hashlib.file_digest(f, "sha256").hexdigest()


def assemble(out, *, source=ROOT):
    out.mkdir(parents=True, exist_ok=False)
    for name in ("Cargo.toml", "Cargo.lock"):
        shutil.copyfile(source / name, out / name)
    shutil.copytree(source / "src", out / "src")
    if (out / "src/stages/trial.rs").exists():
        raise ValueError("unexpected module")
    shutil.copyfile(HERE / "trial.rs", out / "src/stages/trial.rs")
    with (out / "src/stages.rs").open("a", encoding="utf-8", newline="\n") as f:
        print("\npub mod trial;", file=f)
    (out / "examples").mkdir()
    with (out / "examples/replay.rs").open("x", newline="\n") as f:
        print(
            """fn main() -> soil_fem_3d::Result<()> {
    let args: Vec<_> = std::env::args().collect();
    soil_fem_3d::stages::trial::probe(std::path::Path::new(&args[1]), &args[2])
}""",
            file=f,
        )


def build(out):
    assemble(out)
    subprocess.run(
        ["cargo", "build", "--locked", "--offline", "--release", "--example", "replay"],
        check=True,
        cwd=out,
    )
    return (
        out
        / "target/release/examples"
        / ("replay.exe" if sys.platform == "win32" else "replay")
    )


def inputs(folder, record):
    doc = json.loads(record.read_bytes())
    if (
        doc["folder"] != "xy2-ny1"
        or doc["original_level"] is not True
        or doc["complete"] is not False
    ):
        raise ValueError("expected original incomplete xy2")
    for name in (
        "mesh.json",
        "case.json",
        "ground.json",
        "parent-quads.json",
        "reference-map.json",
        "result.json",
    ):
        if sha(folder / name) != doc["files_sha256"][name]:
            raise ValueError("input differs: " + name)


def replay(folder, record, binary, output, mode):
    inputs(folder, record)
    digest = sha(binary)
    print("begin", mode, digest, flush=True)
    with output.open("xb") as f:
        subprocess.run([binary, folder, mode], stdout=f, check=True)
    inputs(folder, record)
    if sha(binary) != digest:
        raise ValueError("diagnostic changed")
    print("completed", mode, sha(output), flush=True)


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("folder", type=Path, help="xy2-ny1 with failed result.json")
    cli.add_argument("out", type=Path)
    cli.add_argument("--record", type=Path, default=HERE.parent / "xy2-cutback.json")
    args = cli.parse_args()
    inputs(args.folder, args.record)
    binary = build(args.out)
    for mode in MODES:
        replay(args.folder, args.record, binary, args.out / (mode + ".jsonl"), mode)
