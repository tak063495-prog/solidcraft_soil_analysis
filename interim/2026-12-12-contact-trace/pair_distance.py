"""Test whether both saved P4 displacement balls can contain one common point."""

import argparse
import hashlib
import json
import math
from pathlib import Path

import numpy as np
from trace_bound import chain

P8 = chain.face.base.prev.P8 / "c02"
RADIUS_NM = 10


def squared_distance(x, y):
    # Exact dyadic arithmetic. Sum at the largest denominator encountered.
    total = 0
    scale = 0
    for a, b in zip(x, y, strict=True):
        if a == b:
            continue
        i, p = float(a).as_integer_ratio()
        j, q = float(b).as_integer_ratio()
        if p < q:
            i *= q // p
        elif p > q:
            j *= p // q
        shift = 2 * (max(p, q).bit_length() - 1)
        if shift > scale:
            total <<= shift - scale
            scale = shift
        total += (i - j) ** 2 << (scale - shift)
    return total, 1 << scale


def classify(x, y):
    top, bottom = squared_distance(x, y)
    apart = top * 10**18 > (2 * RADIUS_NM) ** 2 * bottom
    return apart, math.sqrt(top * 10**18 / (4 * bottom))


def spans(ids):
    results = []
    for i in ids:
        if results and i == results[-1][1] + 1:
            results[-1][1] = i
        else:
            results.append([i, i])
    return results


def geometry():
    model = chain.face.base.prev.p6.face.ref
    names = (
        "joint-water-column-tet10-mesh",
        "ground-joint-water-mc",
        "stages-joint-water-cycle",
    )
    cases = [
        json.loads((model.ROOT / "examples" / (s + ".json")).read_bytes())
        for s in names
    ]
    free = np.isnan(model.geometry(*cases, 4, 6).constraint)
    if free.shape != (750,) or free.sum() != 600:
        raise ValueError("different displacement space")
    return free


def compare():
    free = geometry()
    hashes = {}
    cases = []
    for side in ("plus", "minus"):
        path = P8 / side / "kinematics.npz"
        hashes[side] = hashlib.sha256(path.read_bytes()).hexdigest()
        with np.load(path, allow_pickle=False) as source:
            u, clock = source["u"], source["clock"]
        if (
            u.shape != (4156, 750)
            or u.dtype != np.float64
            or not np.isfinite(u).all()
            or clock.shape != (4156, 3)
            or not np.isfinite(clock).all()
        ):
            raise ValueError("invalid kinematics")
        cases.append((u, clock))
    (plus, clock), (minus, other) = cases
    if not np.array_equal(clock, other) or not np.array_equal(
        plus[:, ~free], minus[:, ~free]
    ):
        raise ValueError("different paths")
    phases = []
    for phase in range(7):
        ids = np.flatnonzero(clock[:, 0] == phase)
        if not len(ids) or not np.all(np.diff(ids) == 1):
            raise ValueError("different stage numbering")
        times = []
        floors = []
        for i in ids:
            apart, floor = classify(plus[i, free], minus[i, free])
            floors.append(floor)
            if apart:
                times.append(int(i) + 1)
        phases.append(
            {
                "phase": phase,
                "start": int(ids[0]) + 1,
                "stop": int(ids[-1]) + 1,
                "disjoint": len(times),
                "disjoint_ranges": spans(times),
                "largest_lower_nm": max(floors),
                "peak_step": int(ids[np.argmax(floors)]) + 1,
            }
        )
    if sum(row["stop"] - row["start"] + 1 for row in phases) != 4156:
        raise ValueError("missing inputs")
    return {
        "source_sha256": hashes,
        "total": 4156,
        "free_dofs": int(free.sum()),
        "radius_nm": RADIUS_NM,
        "disjoint": sum(row["disjoint"] for row in phases),
        "phases": phases,
        "full_history_relative_upper": None,
        "passed": False,
    }


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("output", type=Path)
    p.add_argument("--check", action="store_true")
    args = p.parse_args()
    result = compare()
    if args.check:
        if result != json.loads(args.output.read_bytes()):
            raise ValueError("mismatch")
    else:
        with args.output.open("x", encoding="utf8", newline="\n") as f:
            print(json.dumps(result, indent=2, allow_nan=False), file=f)
    print(result["disjoint"], "disjoint pairs")
