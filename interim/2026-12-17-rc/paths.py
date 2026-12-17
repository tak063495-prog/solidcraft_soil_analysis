"""Compare Tri6 strength-reduction endpoints, separately from fixed-F paths."""

import argparse
import json
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "2026-12-17-beta"))
import controls
from slope_audit import audit

MESH = json.loads(controls.FIXTURE.read_bytes())["mesh"]
PAIRS = (
    (1.30, 59, "land1", "land4"),
    (1.33, 73, "to133by1", "to133by4"),
    (1.3375, 79, "to13375by1", "to13375by16"),
)


def fields(source, model):
    with np.load(source, allow_pickle=False) as f:
        controls.require(
            controls.signature(f) == MESH and f["stress"].shape == (19200, 4),
            "changed mesh",
        )
        return f["progress"], f["u"], model.full(f["u"][-1])[model.ids]


def compare(a, b, n, target):
    # The two paths must actually differ. A cutback can silently turn a
    # requested bisection into a quartering, giving the same two histories.
    pa, ua, x = a
    pb, ub, y = b
    controls.require(0 < n < min(len(pa), len(pb)) and len(pa) < len(pb), "not refined")
    np.testing.assert_array_equal(pa[:n], pb[:n])
    np.testing.assert_array_equal(ua[:n], ub[:n])
    for p in (pa, pb):
        controls.require(
            p[n - 1, 0] == 1
            and p[-1, 5] == target
            and (p[n:, 0] == 1).all()
            and np.min(np.diff(p[n - 1 :, 5])) > 0,
            "different endpoint",
        )
    controls.require(
        max(np.diff(pa[n - 1 :, 5])) > max(np.diff(pb[n - 1 :, 5])),
        "no reduction in step size",
    )
    changes = np.linalg.norm(x - y, axis=1)
    return {
        "target": target,
        "common": n,
        "start": float(pa[n - 1, 5]),
        "step_counts": [len(pa) - n, len(pb) - n],
        "relative": float(np.linalg.norm(x - y) / np.linalg.norm(y)),
        "max_change_mm": float(1000 * changes.max()),
        "peak_point": int(changes.argmax()),
    }


def paired(folder, exe):
    paths = {}
    checks = []
    model = controls.plane.Plane(4, 2)
    for target, n, coarse, fine in PAIRS:
        data = []
        for name in (coarse, fine):
            path = folder / (name + ".npz")
            record = audit(path, exe)
            data.append(fields(path, model))
            controls.require(
                record["mode"] == "reduction" and record["max_load_step"] <= 1 / 32,
                "wrong load history",
            )
            paths[name] = record
        report = compare(*data, n, target)
        report["paths"] = [coarse, fine]
        checks.append(report)
        print(report, flush=True)
    return {"mesh": MESH, "pairs": checks, "paths": paths}


FIXED = (
    "plane125s16",
    "plane130s32",
    "plane130s64",
    "direct130",
    "return130",
    "guard130",
)
REDUCTIONS = ("reductions40", "reductions80", "restart135")


def compare_start(folder):
    """Compare two paths that diverge earlier than the last reduction step."""
    model = controls.plane.Plane(4, 2)
    earlier = fields(folder / "reductions40.npz", model)
    reference = fields(folder / "land4.npz", model)
    p, u, x = earlier
    q, v, y = reference
    np.testing.assert_array_equal(p[:43], q[:43])
    np.testing.assert_array_equal(u[:43], v[:43])
    controls.require(
        p[43, 5] != q[43, 5]
        and p[-1, 5] == q[-1, 5] == 1.3
        and p[-1, 0] == q[-1, 0] == 1
        and x.shape == y.shape == (661, 2),
        "different reduction comparison",
    )
    return {
        "start": float(p[42, 5]),
        "common": 43,
        "relative": float(np.linalg.norm(x - y) / np.linalg.norm(y)),
        "max_change_mm": float(np.max(np.linalg.norm(x - y, axis=1)) * 1000),
    }


def controls_report(folder, exe):
    cases = []
    for name in FIXED:
        if name.startswith("plane"):
            strength, steps = map(int, name[5:].split("s"))
        else:
            strength, steps = 130, 16
        q, _ = controls.inspect(folder / (name + ".npz"), exe, strength, steps, MESH)
        cases.append({**q, "name": name})
    staged = {}
    for name in REDUCTIONS:
        path = folder / (name + ".npz")
        with np.load(path, allow_pickle=False) as data:
            controls.require(controls.signature(data) == MESH, "mesh mismatch")
        record = audit(path, exe)
        controls.require(
            record["mode"] == "reduction" and record["max_load_step"] <= 1 / 32,
            "wrong stage",
        )
        print(name, record["rust"], record["history"][-1], flush=True)
        staged[name] = record
    return {"mesh": MESH, "cases": cases, "staged": staged}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("folder", type=Path)
    parser.add_argument("exe", type=Path)
    parser.add_argument("--out", type=Path)
    parser.add_argument("--fixed", action="store_true")
    opt = parser.parse_args()
    if not __debug__:
        parser.error("enable assertions")
    if opt.fixed:
        expected = "fixed.json"
        result = controls_report(opt.folder, opt.exe)
        if not opt.out:
            earlier = compare_start(opt.folder)
            controls.require(
                earlier == json.loads((HERE / "earlier.json").read_bytes()),
                "different loading sensitivity",
            )
            print(earlier)
    else:
        expected = "pairs.json"
        result = paired(opt.folder, opt.exe)
    if opt.out:
        with opt.out.open("x", encoding="utf8", newline="\n") as f:
            json.dump(result, f, allow_nan=False, indent=2)
            f.write("\n")
    else:
        controls.require(
            result == json.loads((HERE / expected).read_bytes()), "different replay"
        )
