"""Try bounded vector Aitken relaxation at the original h7 failed increment."""

import argparse
import hashlib
import json
import os
import subprocess
from pathlib import Path

from compare import require
from experiment import HERE, PREVIOUS, REFERENCE, ROOT, frozen, replay, sources
from growth import STAGES, binary
from parent_probe import TRIAL, expected

SOURCE = PREVIOUS / "trial/trial.rs"
BEFORE = PREVIOUS / "trial/h7.jsonl"
PINS = {
    "source": "956cbc621d1cb2a6621906e682adb93617b70640e73c83160ee9762a39fba9e0",
    "raw": "d518abeb2b20526864b45c7fd6cb1ed1c92dd33774fe3ba2f60cac3cc4291f9b",
    "record": "9d19d74809b86728b02974803ac6e84b2e627bf43ff95c1c91539c3c3cee1852",
}
ANCHOR = b"""    if mode == "h7" {
        assert_eq!(hash_json(attempt)?, hash_json(&held_out)?);
    }"""
PIN = "9508cad77b0f054d45fd508d9cf488fb896f658b8dae628aea3d5addf58bbaf2"


def trial():
    for path, key in [(SOURCE, "source"), (BEFORE, "raw"), (REFERENCE, "record")]:
        require(replay.sha(path) == PINS[key], "changed reference " + key)
    raw = SOURCE.read_bytes()
    # The original probe demands a bit-exact rejection. The new probe must
    # retain the original input, parent and failure record, but can converge.
    require(raw.count(ANCHOR) == 1, "unknown h7 trace")
    return raw.replace(ANCHOR, b'    assert_eq!(mode, "h7");')


def transform(raw):
    require(hashlib.sha256(raw).hexdigest() == expected()[STAGES], "unexpected stages")
    insert = (HERE / "aitken.rs.inc").read_bytes()
    for key, sub in [
        (
            b"        let mut contact_predictors = Vec::new();",
            b"        let mut last_direction: Option<(DVector<f64>, f64)> = None;\n        let mut contact_predictors = Vec::new();",
        ),
        (
            b"            let mut alpha = 1.;",
            insert + b"            let mut alpha = 1.;",
        ),
        (
            b"            for _ in 0..16 {\n                let mut candidate = u.clone();",
            b"            for _ in 0..(16 - usize::from(extra_tested)) {\n                let mut candidate = u.clone();",
        ),
        (
            b"                        u = candidate;",
            b"                        if alpha == 1. { last_direction = Some((correction.clone(), 1.)); }\n                        u = candidate;",
        ),
    ]:
        require(raw.count(key) == 1, "unknown Newton loop")
        raw = raw.replace(key, sub)
    return raw


def manifest():
    pins = expected()
    pins[STAGES] = PIN
    pins[TRIAL] = hashlib.sha256(trial()).hexdigest()
    return pins


def prepare(work):
    pins = manifest()
    frozen(work)
    (work / STAGES).write_bytes(transform((work / STAGES).read_bytes()))
    (work / TRIAL).write_bytes(trial())
    require(sources(work) == pins, "changed source")
    subprocess.run(
        ["cargo", "build", "--release", "--offline", "--locked", "--example", "replay"],
        cwd=work,
        check=True,
    )
    require(sources(work) == pins, "changed build")
    build = {"binary": replay.sha(binary(work)), "files": pins, "pins": PINS}
    (work / "build.json").write_text(
        json.dumps(build, indent=2) + "\n", encoding="utf8", newline="\n"
    )


def verify(work, source):
    replay.inputs(source, REFERENCE)
    build = json.loads((work / "build.json").read_bytes())
    require(
        sources(work) == manifest() == build["files"]
        and build["pins"] == PINS
        and replay.sha(binary(work)) == build["binary"],
        "build mismatch",
    )
    return build


def execute(work, source):
    require(not (work / "stop").exists(), "stopped")
    verify(work, source)
    with (work / "h7.jsonl").open("xb") as output:
        subprocess.run([binary(work), source, "h7"], check=True, stdout=output)
    verify(work, source)


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("work", type=Path)
    cli.add_argument("--run", type=Path, help="original failed xy2 job")
    args = cli.parse_args()
    root = (ROOT / "runs").resolve()
    work = args.work.resolve()
    require(
        work.is_relative_to(root)
        and work != root
        and not os.environ.get("CARGO_TARGET_DIR"),
        "private build required",
    )
    if args.run:
        execute(work, args.run.resolve())
    else:
        prepare(work)
