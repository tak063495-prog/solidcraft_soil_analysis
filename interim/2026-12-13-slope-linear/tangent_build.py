"""Isolated MC diagnostic with the same parent, strain convention and subdivisions."""

import argparse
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

MODE = "tangent_map"


def code():
    source = force_lab.code()
    driver = "src/stages/trial.rs"
    source[driver] = inject(source[driver].decode(), force_lab.MODE, MODE).encode()
    original = (HERE / "force_lab.rs.inc").read_text(encoding="utf8")
    head = original[: original.index("        let command =")]
    local = (HERE / "tangent_map.rs.inc").read_text(encoding="utf8")
    stage = "src/stages.rs"
    source[stage] = inject(source[stage].decode(), original, head + local).encode()
    return source


def check(work):
    return partition_limit.check(work, code)


def build(work, job):
    require(
        work.is_relative_to((ROOT / "runs").resolve())
        and not work.exists()
        and not work.is_relative_to(job),
        "fresh work folder required",
    )
    late_switch.validate(job)
    files = code()
    frozen(work, wider.VERSION)
    for name, raw in files.items():
        (work / name).write_bytes(raw)
    for name in ("inputs/mesh.json", "incomplete.json"):
        shutil.copyfile(job / name, work / Path(name).name)
    execute(work, check, ())


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("work", type=Path)
    parser.add_argument("job", type=Path)
    args = parser.parse_args()
    build(args.work.resolve(), args.job.resolve())
