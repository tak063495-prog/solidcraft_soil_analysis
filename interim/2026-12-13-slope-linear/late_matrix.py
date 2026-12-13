"""Record the tenth original system and residual samples with denser ILUT."""

import argparse
import shutil
import subprocess
from pathlib import Path

import late_switch
from compare import require
from experiment import HERE, ROOT, frozen, replay, sources
from late_switch import FAILED, REFERENCE, VERSION
from retain import BINARY, execute

MODE = "r500_denser"


def code(*, refined=False):
    trial = late_switch.driver().decode()
    for old, new in [
        (late_switch.MODE, MODE),
        ("0.001,", "0.0001,"),
        ("fill_limit: 200", "fill_limit: 400"),
    ]:
        require(trial.count(old) == 1, "unexpected trial")
        trial = trial.replace(old, new)
    linear = subprocess.check_output(
        ["git", "cat-file", "blob", VERSION + ":src/linalg.rs"], cwd=ROOT
    ).decode()
    site = "    gmres_ilu0_with_cancel(matrix, rhs, tolerance, options, || false)"
    require(linear.count(site) == 1, "unexpected GMRES entry")
    record = (HERE / "late_matrix.rs.inc").read_text(encoding="utf8").rstrip()
    linear = linear.replace(site, record)
    if refined:
        from refine_restart import compensate

        linear = compensate(linear)
    return trial.encode(), linear.encode()


def check(work, *, refined=False):
    driver, linear = code(refined=refined)
    stages = subprocess.check_output(
        ["git", "cat-file", "blob", VERSION + ":src/stages.rs"], cwd=ROOT
    )
    require(
        (work / "src/stages.rs").read_bytes() == stages + b"\npub mod trial;\n"
        and (work / "src/linalg.rs").read_bytes() == linear
        and (work / "src/stages/trial.rs").read_bytes() == driver
        and replay.sha(work / "mesh.json") == REFERENCE["files_sha256"]["mesh.json"]
        and replay.sha(work / "incomplete.json") == FAILED,
        "unexpected matrix trial",
    )
    return {
        "revision": VERSION,
        "binary": replay.sha(work / BINARY),
        "files": sources(work),
        "input": FAILED,
    }


def run(work, job, *, refined=False):
    require(
        work.is_relative_to((ROOT / "runs").resolve())
        and not work.exists()
        and not work.is_relative_to(job),
        "fresh directory in runs",
    )
    late_switch.validate(job)
    driver, linear = code(refined=refined)
    frozen(work, VERSION)
    (work / "src/stages/trial.rs").write_bytes(driver)
    (work / "src/linalg.rs").write_bytes(linear)
    shutil.copyfile(job / "inputs/mesh.json", work / "mesh.json")
    shutil.copyfile(job / "incomplete.json", work / "incomplete.json")
    execute(work, lambda p: check(p, refined=refined), (MODE,))


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("work", type=Path)
    cli.add_argument("job", type=Path)
    cli.add_argument("--refined", action="store_true")
    args = cli.parse_args()
    run(args.work.resolve(), args.job.resolve(), refined=args.refined)
