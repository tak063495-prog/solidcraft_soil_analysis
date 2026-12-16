"""Reassemble each independent cell run from the exported results."""

import json
import sys
from pathlib import Path

from graded import mesh

# isort: split
from layers import cell_audit, surface


def audit(job, exe):
    if not __debug__:
        raise RuntimeError("enable assertions")
    label = job.name
    inputs = mesh(label)
    level = {"reference": 4, "balanced": 3}.get(label, 2)
    height = sorted({pt[2] for pt in inputs[0]["nodes"]})[2]
    params = (level, 3, 8, True, 1, height)
    row = cell_audit.audit(job, params, exe, expected=inputs)
    faces = surface.surface(inputs[0], cell_audit.read(job / "result.json"), row)
    return {"case": row, "face": faces}


if __name__ == "__main__":
    exe, root = map(Path, sys.argv[1:3])
    for label in sys.argv[3:]:
        report = audit(root / label, exe)
        (root / (label + ".cell.json")).write_text(
            json.dumps(report, indent=2, allow_nan=False) + "\n",
            encoding="utf8",
            newline="\n",
        )
        print(label, report["case"]["frames"][-1], flush=True)
