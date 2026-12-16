import json
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
R = HERE.parent / "2026-12-16-refinement"
sys.path.insert(0, str(R))

from advance import plane, require
from slope_audit import audit


def report(root, exe):
    result = {}
    fields = []
    for name in ("staggered", "delaunay"):
        path = root / (name + ".npz")
        data = audit(path, exe)
        m = plane.Plane(4, 2, diagonal=name)
        with np.load(path, allow_pickle=False) as d:
            require(
                d["factor"] == 1.35
                and len(m.cells) == 6400
                and d["progress"][-1, 0] == 1.0,
                "incomplete slope",
            )
            require(np.array_equal(m.cells, d["cells"]), "unknown mesh")
            field = m.full(d["u"][-1])[m.ids]
        fields.append(field)
        require(
            data["samples"] == 661
            and data["mode"] == "fixed"
            and data["points_per_element"] == 3,
            "different reference",
        )
        triangles = m.coords[m.cells[:, :3]]
        area = np.linalg.det(triangles[:, 1:] - triangles[:, :1]) / 2
        data["area_m2"] = area.sum()
        data["min_area_m2"] = area.min()
        data["nodes"] = len(m.coords)
        data["force_kn"] = float(20.0 * area.sum())
        data["free_force_kn"] = float(-np.sum(m.load))
        data["free_components"] = len(m.load)
        data["observations_mm"] = (field * 1000).tolist()
        data["reference_mm"] = (m.target * 1000).tolist()
        data["points"] = m.coords[m.ids].tolist()
        result[name] = data
        print(name, data["rust"], data["relative_l2"], flush=True)
    return {
        "cases": result,
        "relative_to_staggered": float(
            np.linalg.norm(fields[0] - fields[1]) / np.linalg.norm(fields[0])
        ),
    }


if __name__ == "__main__":
    root, exe, out = map(Path, sys.argv[1:])
    summary = report(root, exe)
    with out.open("x", encoding="utf8", newline="\n") as f:
        json.dump(summary, f, allow_nan=False, indent=2)
        f.write("\n")
