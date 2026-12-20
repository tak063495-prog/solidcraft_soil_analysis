"""Replay the original Tri6 benchmark at fixed strength using Python and Rust."""

import argparse
import hashlib
import json
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
INTERIM = HERE.parent
sys.path[:0] = [
    str(INTERIM / "2026-12-16-continued"),
    str(INTERIM / "2026-12-16-convergence"),
]
from replay import replay
from verify_tri6 import plane, require, signature

FIXTURE = INTERIM / "2026-12-17-continuation" / "slope.json"
CASES = ((100, 16), (100, 32), (120, 16), (120, 32), (130, 16))


def inspect(path, exe, strength, steps, mesh, *, ordered=False):
    model = plane.Plane(4, 2)
    F = strength / 100
    with np.load(path, allow_pickle=False) as data:
        require(
            signature(data) == mesh and not data.get("midpoints", False),
            "wrong geometry",
        )
        for name in ("coords", "cells", "load", "free", "ids"):
            np.testing.assert_array_equal(data[name], getattr(model, name))
        u, progress = data["u"], data["progress"]
        require(
            len(u) > 0
            and u.shape == (len(progress), len(model.load))
            and progress.shape[1] == 5
            and data["stress"].shape == (19200, 4)
            and np.isfinite(u).all()
            and np.isfinite(progress).all()
            and float(data.get("factor", F)) == F,
            "different history",
        )
        q = progress[:, 0]
        delta = np.diff(q, prepend=0.0)
        require(
            (delta > 0).all() and delta.max() <= 1 / steps and q[-1] <= 1,
            "not monotone",
        )
        prior = np.zeros_like(data["stress"])
        old = np.zeros_like(model.load)
        history = []
        for v, row in zip(u, progress, strict=True):
            err, _, prior, _, _count, strain = model.evaluate(
                v - old, prior, row[0], F, False
            )
            require(
                0 <= err < 1e-9 and 0 <= row[1] < 1e-9 and abs(strain - row[3]) < 2e-12,
                "unbalanced committed increment",
            )
            field = model.full(v)
            history.append(
                [
                    float(row[0]),
                    float(1000 * np.linalg.norm(field[model.ids], axis=1).max()),
                    float(err),
                ]
            )
            old = v
        np.testing.assert_allclose(prior, data["stress"], atol=1.0e-8, rtol=0.0)
    result = replay(
        exe, path, F, expected_residuals=np.array(history)[:, 2], ordered=ordered
    )
    require(
        0 <= result["relative_free_residual"] < 1e-9
        and 0 <= result["reaction_error_kn"] < 1.0e-6
        and 0 <= result["stress_error_kpa"] < 1.0e-8
        and result["progress"] == q[-1]
        and result["increments"] == len(q),
        "independent replay failed",
    )
    record = {
        "factor": F,
        "steps": steps,
        "sha256": hashlib.sha256(path.read_bytes()).hexdigest(),
        "rust": result,
        "history": history,
    }
    print(path.name, result, flush=True)
    return record, field[model.ids]


def controls(folder, exe):
    fixed = json.loads(FIXTURE.read_bytes())
    fields = {}
    records = []
    for level, n in CASES:
        record, field = inspect(
            folder / f"plane{level}s{n}.npz", exe, level, n, fixed["mesh"]
        )
        records.append(record)
        if record["rust"]["progress"] == 1.0:
            fields[level, n] = field
    changes = {}
    for level in (100, 120):
        if (level, 16) in fields and (level, 32) in fields:
            finer = fields[level, 32]
            changes[str(level)] = float(
                np.linalg.norm(fields[level, 16] - finer) / np.linalg.norm(finer)
            )
    return {"mesh": fixed["mesh"], "cases": records, "step_change": changes}


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("folder", type=Path)
    p.add_argument("exe", type=Path)
    p.add_argument("--out", type=Path)
    args = p.parse_args()
    if not __debug__:
        p.error("assertions required")
    report = controls(args.folder, args.exe)
    if args.out:
        with args.out.open("x", encoding="utf8", newline="\n") as f:
            json.dump(report, f, indent=2, allow_nan=False)
            f.write("\n")
    elif report != json.loads((HERE / "controls.json").read_bytes()):
        raise ValueError("different controls")
