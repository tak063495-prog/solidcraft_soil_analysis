"""Retain the independent prefix / complete replay log and verify it without raw runs."""

import argparse
import gzip
import json
from pathlib import Path

from bridge_audit import ARCHIVE
from bridge_hold import verify
from bridge_hold_build import check
from compare import canonical, events, load, require
from experiment import HERE, replay
from force_session import digest
from recheck_audit import write

EVIDENCE = HERE / "hold-replay"


def inspect(folder, index):
    build = load(folder / "build.json")
    step = load(ARCHIVE / "build.json")
    require(
        build["revision"] == step["revision"]
        and build["inputs"] == step["inputs"]
        and build["files"].keys() == step["files"].keys()
        and [name for name, h in step["files"].items() if build["files"][name] != h]
        == ["src/stages/trial.rs"],
        "unrelated replay build",
    )
    raw = gzip.decompress((folder / f"{index}.jsonl.gz").read_bytes())
    rows = [json.loads(s) for s in raw.splitlines()]
    report = verify(rows, index, build)
    require(
        report | {"trace": digest(raw)} == load(folder / f"{index}.json"),
        "different evidence",
    )
    return report


def archive(work, source, index, output, validate):
    build = check(work)
    require(build == load(work / "build.json"), "solver changed")
    trace = events(source / "trace.jsonl")
    report = verify(trace, index, build)
    raw = (source / "trace.jsonl").read_bytes()
    receipt = report | {"trace": digest(raw)}
    require(
        receipt == load(source / "receipt.json")
        and receipt["trace"] == replay.sha(source / "trace.jsonl")
        and (index != 4096 or receipt["result"] == replay.sha(source / "result.json")),
        "different replay",
    )
    if not validate:
        output.mkdir(exist_ok=True)
    meta = output / "build.json"
    write(
        meta, (json.dumps(build, indent=2) + "\n").encode(), validate or meta.exists()
    )
    write(output / f"{index}.jsonl.gz", raw, validate)
    write(output / f"{index}.json", canonical(receipt) + b"\n", validate)
    require(inspect(output, index) == report, "different archived result")
    print(index, receipt["increments"], receipt["last_checkpoint"])


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    for key in ("work", "source"):
        cli.add_argument(key, type=lambda p: Path(p).resolve())
    cli.add_argument("index", type=int)
    cli.add_argument("--output", type=Path, default=EVIDENCE)
    cli.add_argument("--check", dest="validate", action="store_true")
    archive(**vars(cli.parse_args()))
