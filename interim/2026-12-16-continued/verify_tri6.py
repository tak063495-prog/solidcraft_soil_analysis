"""Check all accepted states and compare the original mesh and actual final loads."""

import csv
import hashlib
import json
import sys
from pathlib import Path

import numpy as np
from original_tri6 import plane, require
from publish_continued import MESH
from slope_audit import audit


def signature(a):
    h = hashlib.sha256()
    for name, kind in (
        ("coords", "<f8"),
        ("cells", "<i8"),
        ("ids", "<i8"),
        ("free", "u1"),
        ("load", "<f8"),
    ):
        h.update(name.encode())
        h.update(np.ascontiguousarray(a[name], dtype=kind))
    return h.hexdigest()


def check(file, exe, base, *, prefix=0):
    with (
        np.load(file, allow_pickle=False) as a,
        np.load(base, allow_pickle=False) as ref,
    ):
        require(
            a["cells"].shape == (6400, 6) and a["coords"].shape == (13041, 2),
            "wrong mesh",
        )
        require(
            len(a["progress"]) >= prefix and len(ref["progress"]) >= prefix,
            "short prefix",
        )
        for key in ("coords", "cells", "free", "load", "ids"):
            np.testing.assert_array_equal(a[key], ref[key])
        for key in ("progress", "u"):
            np.testing.assert_array_equal(a[key][:prefix], ref[key][:prefix])
        require(
            a["progress"].shape[1] == 5
            and a["factor"] == 1.35
            and a["stress"].shape == (19200, 4)
            and not a.get("midpoints", False)
            and "partitions" not in a,
            "expected fixed factor",
        )
        mesh = signature(a)
        require(mesh == MESH, "changed mesh or boundary forces")
        progress = a["progress"]
        require(
            np.all(np.diff(progress[:, 0], prepend=0) > 0)
            and progress[:, 0].max() <= 1,
            "nonmonotone path",
        )
        require(np.all(np.diff(progress[:, 0], prepend=0) <= 1 / 16), "oversized step")
        full = progress[-1, 0] == 1.0
        if full:
            u = np.zeros(a["free"].size)
            u[a["free"]] = a["u"][-1]
            m = plane.Plane(4, 2)
            field = u.reshape(-1, 2)[a["ids"]]
            diff = field - m.target
            k = int(np.argmax(np.linalg.norm(diff, axis=1)))
            details = {
                "relative_xz": (
                    np.linalg.norm(diff, axis=0) / np.linalg.norm(m.target, axis=0)
                ).tolist(),
                "max_error_mm": float(1000 * np.linalg.norm(diff[k])),
                "max_position": m.coords[m.ids[k]].tolist(),
            }
    info = audit(file, exe)
    require(
        info["mode"] == "fixed"
        and info["diagonal"] == "original"
        and info["rust"]["progress"] == progress[-1, 0]
        and all(r[1] == 1.35 for r in info["history"]),
        "changed loading or elements",
    )
    require(("relative_l2" in info) == full, "premature displacement comparison")
    if full:
        require(
            abs(np.linalg.norm(diff) / np.linalg.norm(m.target) - info["relative_l2"])
            < 1.0e-14,
            "different norm",
        )
        info.update(details)
    info.update(mesh=mesh, shared_increments=prefix)
    return info


def save(file, out, result):
    with out.with_suffix(".json").open("x", encoding="utf8", newline="\n") as f:
        json.dump(result, f, indent=2, allow_nan=False)
        f.write("\n")
    if result["rust"]["progress"] == 1:
        with np.load(file, allow_pickle=False) as a:
            m = plane.Plane(4, 2)
            u = np.zeros(a["free"].size)
            u[a["free"]] = a["u"][-1]
            field = u.reshape(-1, 2)[m.ids]
            with out.with_suffix(".csv").open("x", encoding="utf8", newline="") as f:
                w = csv.writer(f, lineterminator="\n")
                w.writerow(["x_m", "z_m", "ref_x_m", "ref_z_m", "u_x_m", "u_z_m"])
                w.writerows(np.column_stack([m.coords[m.ids], m.target, field]))
    print(file, result["rust"], result.get("relative_l2"), flush=True)


if __name__ == "__main__":
    path, exe, base, out = map(Path, sys.argv[1:5])
    info = check(path, exe, base, prefix=int(sys.argv[5]))
    save(path, out, info)
