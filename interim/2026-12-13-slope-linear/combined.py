"""Measure the production secant predictor with Aitken in two frozen spans."""

import argparse
from pathlib import Path

import secant
from compare import load, require
from experiment import HERE, frozen, replay
from parent_probe import TRIAL

REVISION = "4c2e6cb60d333441c3e1dd4ed203a051a1984169"
EVIDENCE_DIR = HERE / "combined-evidence"
PROBE = HERE / "combined.rs"
ORIGINS = {"passage": (3, 0.46875, 543), "middle": (19, 0.59375, 4453)}
HASHES = {
    "job.json": "7c6b698ba8aa9954833cede0cebb0f9b30962e1c418725e1396dd5687cfa0db7",
    "case.json": "39ddec3e479d708e6a564f1c60244dd539c7076d97168510f60897c3b72915c1",
    "sources.json": "ecb93aaab85730d75709964a9b35ed92d9878032f4d1982cc075b82b72cbc808",
    "passage/origin.json": "2fe772d97ef140bbfb47a96941792a13f990e806001a0caae84b1fe9b8121c1b",
    "passage/target.json": "4ac81373a7af914dcd4e1c15ad126bbc5497bc57a3d495f3188622ece3bad4df",
    "passage/live.jsonl": "0911f100e8795d1b5ca2936a12c0e87057b5df8c9f6ffd35d64dd5c45c15c400",
    "middle/origin.json": "b4f6a379e3cd43ad1b244b0356c969fa77449e291fe4d4a8672b7f4f1a523375",
    "middle/target.json": "8ff69c911c20dcb1ecd35b450b42f4671214b65988a91a2c41ea567db2de92af",
    "middle/live.jsonl": "25385c09f9c2dd783268fe59a930f420b2466a6445fde1bf9d162b08b941be0e",
}


def pinned(file):
    path = EVIDENCE_DIR / file
    require(replay.sha(path) == HASHES[file], "changed reference " + file)
    return path


def controls():
    job = load(pinned("job.json"))
    case = pinned("case.json")
    require(
        job["binding"]["files_sha256"]["inputs/case.json"] == replay.sha(case),
        "case changed",
    )
    return job, load(case)


def references(label):
    require(label in ORIGINS, "unknown interval")
    paths = [
        pinned(label + "/" + f) for f in ("origin.json", "target.json", "live.jsonl")
    ]
    job, _ = controls()
    for i, path in enumerate(paths[:2]):
        record = load(path)
        generation = ORIGINS[label][0] + i
        require(
            record["generation"] == generation
            and record["job_id"] == job["job_id"]
            and record["checkpoint"] == f"recovery-checkpoint-{generation % 2}.json",
            "wrong recovery slot",
        )
    return paths


def manifest():
    files = load(pinned("sources.json"))
    require(files[TRIAL] == replay.sha(PROBE), "changed predictor probe")
    return files


def validate(work, label):
    return secant.validate(
        work, label, files=manifest, refs=references, control=controls
    )


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("work", type=Path)
    command = cli.add_mutually_exclusive_group(required=True)
    command.add_argument("--prepare", action="store_true")
    command.add_argument("--run", nargs=4, metavar=("NAME", "MESH", "FIRST", "LAST"))
    args = cli.parse_args()
    work = args.work.resolve()
    if args.prepare:
        secant.prepare(
            work, assemble=lambda p: frozen(p, REVISION), probe=PROBE, files=manifest
        )
    else:
        label, *paths = args.run
        secant.run(work, label, *map(Path, paths), refs=references, check=validate)
