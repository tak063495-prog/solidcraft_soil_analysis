"""Independent local material replay, with either the original or the last diagnostic parent."""

import argparse
from pathlib import Path

import partition_limit
import wider
from column_probe import inject
from experiment import HERE
from force_native import build

MODE = "force_chain"


def code():
    driver = inject(partition_limit.trial_code(), partition_limit.MODE, MODE)
    stages = inject(
        wider.solver().decode(),
        "report.attempts.len() == 101",
        "report.attempts.len() == 102",
    )
    original = (
        "let trial = if let Some(prediction) = report.predict_displacement(next)? {"
    )
    fragment = (HERE / "force_chain.rs.inc").read_text(encoding="utf8")
    stages = inject(
        stages,
        original,
        "let trial = if report.attempts.len() == 101 "
        + fragment
        + " else if let Some(prediction) = report.predict_displacement(next)? {",
    )
    return {"src/stages/trial.rs": driver.encode(), "src/stages.rs": stages.encode()}


def check(folder):
    return partition_limit.check(folder, code)


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("job", type=Path)
    cli.add_argument("work", type=Path)
    args = cli.parse_args()
    build(args.job.resolve(), args.work.resolve(), source=code, verify=check)
