"""Build a read-only force/tangent evaluator for one archived diagnostic point."""

import argparse
import json
import os
import shutil
from pathlib import Path

import late_switch
import partition_limit
import wider
from column_probe import inject
from compare import require
from experiment import HERE, ROOT, frozen
from retain import execute

MODE = "force_lab"
PROJECTION = HERE / "force-projection"


def code():
    driver = inject(partition_limit.trial_code(), partition_limit.MODE, MODE)
    stages = inject(
        wider.solver().decode(),
        "report.attempts.len() == 101",
        "report.attempts.len() == 102",
    )
    site = "        let mut linear_solves = Vec::new();"
    stages = inject(
        stages,
        site,
        (HERE / "force_lab.rs.inc").read_text(encoding="utf8") + "\n" + site,
    )
    return {"src/stages/trial.rs": driver.encode(), "src/stages.rs": stages.encode()}


def check(work):
    return partition_limit.check(work, code)


def run(work, job):
    require(
        work.is_relative_to((ROOT / "runs").resolve())
        and not work.exists()
        and not work.is_relative_to(job)
        and not os.environ.get("CARGO_TARGET_DIR"),
        "fresh isolated work folder required",
    )
    late_switch.validate(job)
    files = code()
    frozen(work, wider.VERSION)
    for path, raw in files.items():
        (work / path).write_bytes(raw)
    for name in ("inputs/mesh.json", "incomplete.json"):
        shutil.copyfile(job / name, work / Path(name).name)
    execute(work, check, ())
    print(json.dumps(check(work)["binary"]))


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("work", type=Path)
    cli.add_argument("job", type=Path)
    args = cli.parse_args()
    run(args.work.resolve(), args.job.resolve())
