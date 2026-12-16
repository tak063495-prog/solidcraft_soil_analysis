"""Independently verify every pressure cell and replay the previous grid for comparison."""

import json
import sys
from pathlib import Path

import numpy as np
from layers import LEVELS, PRIOR, model

# isort: split
# layers loads cell_grid and registers the earlier verification modules.
import peak
from cell_grid import cell_audit as audit
from cell_grid import surface
from grid_compare import evaluate, transfer

PAIRED = ("z3-10", "z3-8", "z3-7-12")


def inspect(job, key, level, exe, refdata):
    mesh = model(key, level)
    args = (level, 3, 8, True, 1, LEVELS[key][0] / 32)
    row = audit.audit(job, args, exe, expected=mesh)
    face = surface.surface(mesh[0], audit.read(job / "result.json"), row)
    fine, v = refdata
    m, u = peak.field(job)
    err = 1000 * (evaluate(m, u, fine) - v).reshape(-1, 4, 3)
    active = np.unique(peak.ref.cells(fine)[np.array(fine["region_ids"]) == 1])
    assert len(active) == 2197
    diff = np.linalg.norm(err[active], axis=2)
    row["lower_nodes_max_mm"] = diff.max(axis=0).tolist()
    row["lower_nodes_rms_mm"] = np.sqrt((diff**2).mean(axis=0)).tolist()
    return row, face


def run(root, old, exe):
    prev = audit.read(PRIOR / "nc-results.json")
    refjob = old / "inward-2-3"
    assert audit.sha(refjob / "result.json") == prev["reference"]["artifact"]
    fields = {}
    refdata = peak.field(refjob)
    fields["reference"] = surface.surface(
        refdata[0], audit.read(refjob / "result.json"), prev["reference"]
    )
    for i, row in enumerate(prev["layouts"]["inward-2"]["runs"], 1):
        job = old / f"inward-2-{i}"
        assert audit.sha(job / "result.json") == row["artifact"]
        fields[f"inward-2_{i}"] = surface.surface(
            audit.read(job / "inputs/mesh.json"), audit.read(job / "result.json"), row
        )
    cases = {}
    for key in (*PAIRED, *(k for k in LEVELS if k not in PAIRED)):
        rows = []
        for i in (1, 2) if key in PAIRED else (1,):
            label = f"{key}_{i}"
            row, face = inspect(root / label, key, i, exe, refdata)
            fields[label] = face
            rows.append(row)
        result = {"runs": rows}
        if len(rows) == 2:
            a, b = (root / f"{key}_{i}" for i in (1, 2))
            result.update(
                volume=audit.paired(a, b, transfer=transfer),
                peaks=peak.run(a, b)["peaks"],
                surface=surface.compare(fields[key + "_1"], fields[key + "_2"]),
            )
            print(
                key,
                result["volume"][-1]["relative_l2"],
                result["peaks"][-1]["max_nm"],
                result["surface"]["max_node_gap_mm"][-1],
                flush=True,
            )
        cases[key] = result
        print(key, "max", rows[0]["lower_nodes_max_mm"][-1], flush=True)
    for k, v in [("pressure", cases), ("faces", fields)]:
        (root / (k + ".json")).write_text(
            json.dumps(v, indent=2, allow_nan=False) + "\n",
            encoding="utf8",
            newline="\n",
        )


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable assertions")
    run(*map(Path, sys.argv[1:]))
