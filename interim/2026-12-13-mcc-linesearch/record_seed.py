"""Trace only the stopped P9 requests with the changed initial guess."""

import argparse
import os
import shutil
import subprocess
from pathlib import Path

from batch import inputs, require
from build import EXE, prepare
from run import instrument
from seed import NEW, ORIGINAL
from study import payload


def record(work):
    crate = prepare(work)
    instrument(crate)
    path = crate / "src/mcc_midpoint.rs"
    text = path.read_text(encoding="utf8")
    require(
        text.count(ORIGINAL) == 1 and text.count("for iteration in 0..40 {") == 1,
        "unexpected trace implementation",
    )
    path.write_text(text.replace(ORIGINAL, NEW), encoding="utf8", newline="\n")
    target = crate / "target"
    subprocess.run(
        ["cargo", "build", "--locked", "--release", "--example", "mcc_midpoint_trace"],
        cwd=crate,
        check=True,
        env=dict(os.environ, CARGO_TARGET_DIR=str(target)),
    )
    exe = work / ("mcc_midpoint_trace" + EXE)
    shutil.copy2(target / "release/examples" / exe.name, exe)
    cases = [item for item, error in inputs() if error is not None]
    source = work / "stopped.jsonl"
    with source.open("xb") as out:
        out.write(payload(cases))
    subprocess.run([exe, source, work / "trace.jsonl"], check=True)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("work", type=Path)
    record(p.parse_args().work.resolve())
