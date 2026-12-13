"""Build an isolated evaluator of direct gravity loads and predictor-sized partitions."""

import argparse
import os
import shutil
from pathlib import Path

import force_lab
import late_switch
import partition_limit
import wider
from column_probe import inject
from compare import require
from experiment import HERE, ROOT, frozen
from retain import execute

MODE = "force_native"


def code():
    data = force_lab.code()
    driver = inject(data["src/stages/trial.rs"].decode(), force_lab.MODE, MODE)
    stages = inject(
        data["src/stages.rs"].decode(),
        (HERE / "force_lab.rs.inc").read_text(encoding="utf8"),
        (HERE / "force_native.rs.inc").read_text(encoding="utf8"),
    )
    return {"src/stages/trial.rs": driver.encode(), "src/stages.rs": stages.encode()}


def check(work):
    return partition_limit.check(work, code)


def build(job, work, *, source=code, verify=check):
    require(
        work.is_relative_to((ROOT / "runs").resolve())
        and not work.exists()
        and not work.is_relative_to(job)
        and not os.environ.get("CARGO_TARGET_DIR"),
        "fresh isolated output",
    )
    late_switch.validate(job)
    frozen(work, wider.VERSION)
    for path, data in source().items():
        (work / path).write_bytes(data)
    for name in ("inputs/mesh.json", "incomplete.json"):
        shutil.copyfile(job / name, work / Path(name).name)
    execute(work, verify, ())


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("job", type=Path)
    cli.add_argument("work", type=Path)
    args = cli.parse_args()
    build(args.job.resolve(), args.work.resolve())
