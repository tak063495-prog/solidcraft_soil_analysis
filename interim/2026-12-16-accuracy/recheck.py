"""Recompute both slope histories from zero and replay all accepted increments."""

import argparse
import json
import os
import subprocess
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
TRI = HERE.parent / "2026-12-16-refinement" / "advance.py"


def run(out, exe, model):
    if not exe.is_file():
        raise FileNotFoundError(exe)
    out.mkdir(parents=True, exist_ok=False)
    env = {
        **os.environ,
        "OPENBLAS_NUM_THREADS": "1",
        "MKL_NUM_THREADS": "1",
        "OMP_NUM_THREADS": "1",
    }
    names = []

    def call(*args):
        subprocess.run([sys.executable, "-u", *args], check=True, env=env)

    def solve(script, name, args, base=None, steps=32):
        opt = (
            [] if base is None else ["--prefix", out / (base + ".npz"), "--keep", "32"]
        )
        call(script, out / (name + ".npz"), *args, *opt, "--steps", str(steps))
        names.append(name)

    if model in ("both", "q8"):
        opts = ["--order", "3", "--nx", "40", "--nz", "20"]
        solve(HERE / "quad.py", "q3n2s32", opts)
        solve(HERE / "quad.py", "tail256", opts, "q3n2s32", 256)
    if model in ("both", "tri6"):
        opts = ["--diagonal", "quarter"]
        solve(TRI, "quarter32", opts)
        solve(TRI, "qt64", opts, "quarter32", 64)
    report = out / "replay.json"
    call(HERE / "bench.py", out, exe.resolve(), report, *names)
    rows = json.loads(report.read_bytes())["cases"]
    for name, row in rows.items():
        if row["rust"]["progress"] != 1:
            raise ValueError("incomplete gravity path")
        print(name, "661-point relative L2:", format(row["relative_l2"], ".5%"))


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("out", type=Path)
    p.add_argument("exe", type=Path)
    p.add_argument("--model", choices=("both", "q8", "tri6"), default="both")
    a = p.parse_args()
    run(a.out, a.exe, a.model)
