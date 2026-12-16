"""Replay comparisons from completed jobs, with one common sampling grid."""

import json
import sys
from pathlib import Path

import numpy as np
import peak
from cell_grid import cell_audit
from grid_compare import CASES, audit, build, evaluate, read, ref, surface, verify
from peak import sha

KEY = "inward-2"


def reference(root, exe):
    job = root / (KEY + "-3")
    model = build("inward", 3, 0.125)
    row = audit(job, (3, 3, 8, True, 1, 0.125), exe, expected=model)
    face = surface.surface(model[0], read(job / "result.json"), row)
    return {"run": row, "face": face}


def common(root, old):
    fine = root / (KEY + "-3")
    mesh, v = peak.field(fine)
    cells = ref.cells(mesh)
    xyz = np.array(mesh["nodes"])
    lower = np.unique(cells[np.array(mesh["region_ids"]) == 1])
    assert len(lower) == 2197
    sites = np.asarray(mesh["node_sets"]["Seam:a"])
    out = {}
    for key in ["previous", *CASES]:
        runs = []
        for i in (1, 2):
            job = (
                old / ("graded3" if i == 1 else "child3")
                if key == "previous"
                else root / f"{key}-{i}"
            )
            m, u = peak.field(job)
            diff = 1000 * (evaluate(m, u, mesh) - v).reshape(-1, 4, 3)
            rows = []
            for j in range(4):
                ids = lower if j == 3 else np.arange(len(xyz))
                r = np.linalg.norm(diff[ids, j], axis=1)
                worst = ids[r.argmax()]
                rows.append(
                    {
                        "nodes": len(ids),
                        "max_mm": float(r.max()),
                        "at": xyz[worst].tolist(),
                        "rms_mm": float(np.sqrt(np.mean(r * r))),
                        "seam_vertical_max_mm": float(np.abs(diff[sites, j, 2]).max()),
                    }
                )
            runs.append({"artifact": sha(job / "result.json"), "stages": rows})
        print(key, [round(a["stages"][-1]["max_mm"], 7) for a in runs], flush=True)
        out[key] = runs
    return {"reference": sha(fine / "result.json"), "samples": out}


def record(root, old, exe):
    original = []
    faces = []
    for key in ("graded3", "child3"):
        job = old / key
        result = audit(job, cell_audit.CASES[key], exe)
        original.append(result)
        faces.append(
            surface.surface(
                read(job / "inputs/mesh.json"), read(job / "result.json"), result
            )
        )
    base = {
        "runs": original,
        "volume": cell_audit.paired(old / "graded3", old / "child3"),
        "surface": surface.compare(*faces),
    }
    layouts = {"previous": base}
    for key in CASES:
        layouts[key] = verify(root, key, exe)
    data = reference(root, exe)
    checks = common(root, old)
    assert checks["reference"] == data["run"]["artifact"]
    for key, item in layouts.items():
        a, b = (
            (old / "graded3", old / "child3")
            if key == "previous"
            else (root / (key + "-1"), root / (key + "-2"))
        )
        test = peak.run(a, b)
        samples = checks["samples"][key]
        assert (
            [r["artifact"] for r in samples]
            == test["checksums"]
            == [r["artifact"] for r in item["runs"]]
        )
        item.update(peaks=test["peaks"], against_2592=[r["stages"] for r in samples])
    return {
        "layouts": layouts,
        "reference": data["run"],
        "friction_fraction": data["face"]["max_friction_fraction"],
    }


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable assertions")
    root, old, exe = map(Path, sys.argv[1:])
    result = record(root, old, exe)
    target = root / "nc-results.json"
    target.write_text(
        json.dumps(result, indent=2, allow_nan=False) + "\n",
        encoding="utf8",
        newline="\n",
    )
