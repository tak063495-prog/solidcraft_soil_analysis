"""Check the residual before retaining a larger integration partition."""

import argparse
import hashlib
import os
from pathlib import Path

import growth
from compare import require
from experiment import HERE, ROOT

PLAN = ["x8"]
ANCHOR = b"            let mut trust_rejections = 0;"
GROW = b"                if repartition {"
BACKUP = b"            let before_search = partitions.clone();"
HASH = "58c550eb063b89553b5a8e363cc18d0b614a319fa1a4204e8742aa73541916bf"


def install(raw):
    require(
        hashlib.sha256(raw).hexdigest() == growth.manifest()[growth.STAGES],
        "wrong growth source",
    )
    require(
        raw.count(ANCHOR) == raw.count(GROW) == 1 and BACKUP not in raw,
        "unexpected search loop",
    )
    patch = (HERE / "guard.rs.inc").read_bytes().rstrip()
    require(patch.startswith(GROW), "invalid guard")
    return raw.replace(ANCHOR, BACKUP + b"\n" + ANCHOR).replace(GROW, patch)


def transform(raw):
    return install(growth.injected(raw))


def manifest():
    files = growth.manifest()
    files[growth.STAGES] = HASH
    return files


def verify(work):
    return growth.verify(work, expected_files=manifest, plan=PLAN)


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("work", type=Path)
    mode = cli.add_mutually_exclusive_group(required=True)
    mode.add_argument("--prepare", type=Path, help="untouched growth probe")
    mode.add_argument("--run", action="store_true")
    a = cli.parse_args()
    root = (ROOT / "runs").resolve()
    work = a.work.resolve()
    require(
        work.is_relative_to(root)
        and work != root
        and not os.environ.get("CARGO_TARGET_DIR"),
        "private build required",
    )
    if a.prepare:
        origin = a.prepare.resolve()
        growth.verify(origin)
        data = origin / "data"
        growth.prepare(
            work,
            data / "mesh.json",
            data,
            data,
            transform=transform,
            expected_files=manifest,
            plan=PLAN,
        )
    else:
        growth.execute(work, "x8", verify_run=verify)
