"""Regenerate the jobs for cell_audit.py. Requires a fresh output directory."""

import json
import shutil
import subprocess
import sys
from pathlib import Path

from cell_audit import CASES, read, record, settings
from nc_cell import write


def run(binary, root, report):
    if not __debug__:
        raise RuntimeError("run without -O")
    root.mkdir(parents=True)
    exe = root / binary.name
    shutil.copyfile(binary, exe)
    controls = {"air": "dense8", "air12": "t12"}
    for k in [*CASES, *controls]:
        args = settings(*CASES[controls.get(k, k)])
        folder = root / (k + "-in")
        write(
            folder,
            **args,
        )
        if k in controls:
            path = folder / "case.json"
            model = read(path)
            del model["joint_system"]["joints"][0]["exposed_pressure_kpa"]
            path.write_text(
                json.dumps(model, indent=2) + "\n", encoding="utf-8", newline="\n"
            )
        job = root / k
        subprocess.run(
            [
                exe,
                "prepare-durable-stages-job",
                folder / "mesh.json",
                folder / "ground.json",
                folder / "case.json",
                "10" if args["level"] == 2 else "20",
                job,
            ],
            check=True,
        )
        result = subprocess.run([exe, "run-stages-job", job], check=False)
        if k not in controls or not (job / "incomplete.json").exists():
            result.check_returncode()
    record(root, report)


if __name__ == "__main__":
    run(*map(Path, sys.argv[1:]))
