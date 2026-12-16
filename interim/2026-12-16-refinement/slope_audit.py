"""Independently replay constant-strength and staged-reduction histories."""

import json
import sys
from pathlib import Path

import numpy as np
from advance import plane, require

# isort: split
from plane_report import replay, sha


def audit(path, exe, *, model=None):
    with np.load(path, allow_pickle=False) as a:
        steps = a["progress"]
        n = round((len(a["cells"]) / 400) ** 0.5)
        count = len(a["stress"]) // len(a["cells"])
        split = str(a["diagonal"]) if "diagonal" in a else "original"
        if model is None:
            order = (
                "midpoints"
                if a.get("midpoints")
                else {3: 2, 4: "vertex", 6: 4, 7: 5}[count]
            )
            m = plane.Plane(n, order, diagonal=split)
        else:
            require(
                model.diagonal == split and not a.get("midpoints"),
                "inconsistent supplied geometry",
            )
            order = None
            m = model
        if hasattr(m, "number"):
            np.testing.assert_array_equal(
                a["partitions"], [m.number(p) for p in steps[:, 0]]
            )
        else:
            require(
                "partitions" not in a,
                "material substeps require a matching replay model",
            )
        changing = steps.shape[1] == 6
        for key in ["cells", "coords", "free", "ids", "load"]:
            np.testing.assert_array_equal(a[key], getattr(m, key))
        u = a["u"]
        require(
            len(u) > 0
            and steps.shape == (len(u), 6 if changing else 5)
            and np.isfinite(steps).all()
            and np.isfinite(u).all(),
            "invalid history",
        )
        strength = (
            steps[:, 5]
            if changing
            else np.full(len(u), float(a["factor"]) if "factor" in a else 1.35)
        )
        require(changing or strength[0] == 1.35, "wrong benchmark")
        stress = np.zeros((len(m.w), 4))
        old = np.zeros(len(m.load))
        last_load, last_f = 0.0, 1.0 if changing else 1.35
        rows = []
        for row, f, v in zip(steps, strength, u, strict=True):
            load = row[0]
            require(
                (last_load < load <= 1.0 and last_f == f)
                or (load == last_load == 1.0 and last_f < f),
                "unexpected phase",
            )
            err, _, stress, _, _count, du = m.evaluate(v - old, stress, load, f, False)
            require(
                err < 1e-9 and 0 <= row[1] < 1e-9 and abs(du - row[3]) < 2e-12,
                "unbalanced increment",
            )
            peak = float(np.linalg.norm(m.full(v)[m.ids], axis=1).max()) * 1000
            rows.append([load, f, peak, err])
            last_load, last_f, old = load, f, v
        np.testing.assert_allclose(a["stress"], stress, rtol=0, atol=1e-8)
    check = replay(exe, path, expected_residuals=np.array(rows)[:, 3])
    require(
        check["relative_free_residual"] < 1e-9
        and check["reaction_error_kn"] < 1e-6
        and check["stress_error_kpa"] < 1e-8,
        "independent replay failed",
    )
    info = {
        "sha256": sha(path),
        "elements": len(m.cells),
        "points_per_element": count,
        "midpoints": order == "midpoints",
        "diagonal": split,
        "mode": "reduction" if changing else "fixed",
        "rust": check,
        "max_load_step": float(np.diff(steps[:, 0], prepend=0).max()),
        "history": rows,
    }
    if not changing and last_load == 1:
        target = m.target
        d = np.linalg.norm(m.full(old)[m.ids] - target, axis=1)
        info["samples"] = len(d)
        info["relative_l2"] = float(np.linalg.norm(d) / np.linalg.norm(target))
        info["relative_max"] = float(d.max() / np.linalg.norm(target, axis=1).max())
    return info


if __name__ == "__main__":
    exe, root = map(Path, sys.argv[1:3])
    for name in sys.argv[3:]:
        info = audit(root / (name + ".npz"), exe)
        print(name, info["history"][-1], info.get("relative_l2"), flush=True)
        (root / (name + ".audit.json")).write_text(
            json.dumps(info, indent=2, allow_nan=False) + "\n",
            encoding="utf8",
            newline="\n",
        )
