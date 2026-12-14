"""Build a separate replay executable for uninterrupted gravity and the recorded hold stage."""

import argparse
import shutil
from pathlib import Path

from bridge_build import BINARY, INPUTS, VERSION, code
from compare import load, require
from experiment import HERE, ROOT, frozen, replay, sources
from retain import execute


def driver():
    files = code()
    name = "src/stages/trial.rs"
    marker = "    let scale = norm(&target.load).max(1.);"
    trial = files[name].decode()
    require(trial.count(marker) == 1, "changed solver entry")
    prefix = (
        trial.split(marker)[0]
        .replace("Checkpoint, ", "")
        .replace("BufWriter, Read, Write", "BufWriter, Write")
    )
    files[name] = prefix.encode() + (HERE / "bridge_hold.rs.inc").read_bytes()
    return files


def check(work):
    require(
        all((work / k).read_bytes() == v for k, v in driver().items()),
        "different replay solver",
    )
    for k, h in INPUTS.items():
        require(replay.sha(work / k) == h, "different replay source " + k)
    return {
        "revision": VERSION,
        "binary": replay.sha(work / BINARY),
        "files": sources(work),
        "inputs": INPUTS,
    }


def prepare(lab, work):
    from bridge_build import check as original

    require(
        work.is_relative_to((ROOT / "runs").resolve())
        and not work.exists()
        and not work.is_relative_to(lab),
        "new isolated directory required",
    )
    require(
        original(lab) == load(HERE / "accepted-gravity/build.json"), "wrong step solver"
    )
    frozen(work, VERSION)
    for k, v in driver().items():
        (work / k).write_bytes(v)
    for key in INPUTS:
        shutil.copyfile(lab / key, work / key)
    execute(work, check, ())


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("lab", type=Path)
    cli.add_argument("work", type=Path)
    args = cli.parse_args()
    prepare(args.lab.resolve(), args.work.resolve())
