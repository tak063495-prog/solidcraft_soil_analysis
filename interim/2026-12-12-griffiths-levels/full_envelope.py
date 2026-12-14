"""Bound depth variation across both independent slabs of the full-width slope."""

import argparse
import json
import math
from itertools import combinations
from pathlib import Path

import numpy as np
from audit_level import REFERENCE, comparison, sha
from audit_managed import require
from fine_compare import sites, subdivide
from fine_envelope import bounds, corrected, integers, nets, prism_cells, squares
from fine_half import correspondence, geometry
from fine_history import layout, read
from full_check import load_field, verify_record
from full_peak import certify, check_witness


def setup():
    front, full = geometry()
    layers = correspondence(front, full)
    grid, plan = layout(full)
    front_id = np.full(len(full["nodes"]), -1, dtype=int)
    front_id[layers[0]] = np.arange(len(front["nodes"]))
    slab_grid = front_id[grid[:3]]
    cells, links = prism_cells(front, slab_grid)
    require(
        np.array_equal(layers[0][slab_grid], grid[:3])
        and np.array_equal(layers[1][slab_grid], grid[4:1:-1]),
        "different projected positions",
    )
    ids = sites(plan, slab_grid, cells)
    ref, unit = integers(comparison.load_reference(REFERENCE)["displacement_xz_m"])
    return grid, layers, cells, links, ids, max(squares(ref)), unit, full["nodes"]


def enclosure(field, grid, layers, cells, links):
    # The connectivity correspondence reorders the back block into the same
    # local x,z orientation. Never copy, average or constrain its displacements.
    values, scale = integers(field)
    require(
        abs(values).max() * 64 <= scale, "nodal magnitude exceeds gradient allowance"
    )
    front, back = (nets(values[ids], cells, links) for ids in layers)
    control = np.concatenate((front, back), axis=1)
    upper = bounds(control)
    sampled = np.maximum.reduce(
        [
            squares(values[grid[i]] - values[grid[j]])
            for i, j in combinations(range(5), 2)
        ]
    )
    return control, upper, sampled, scale


def refine(control, upper, low, scale, limit_sq, unit):
    """Bisect candidate prisms. Scaling squared controls by 16² keeps sums exact."""
    require(np.all(16 * low <= upper), "a prism missed a measured node")
    # Refine any prism which could change the global maximum or the final
    # 1% decision. A new child must contain its own original nodal values.
    refined = []
    peak = 16 * max(low)
    result = upper * 256
    for i, (a, b) in enumerate(zip(low, upper, strict=True)):
        if b == 16 * a:
            continue
        if b <= peak and (100 * corrected(b, scale) * unit) ** 2 <= limit_sq * 10**24:
            continue
        child = max(bounds(subdivide(control[i])))
        require(16 * 256 * a <= child <= 256 * b, "inconsistent local enclosure")
        result[i] = child
        refined.append(i + 1)
    return result, refined


def assess(path, model, *, selective=False):
    d = read(path)
    number = path.stem.removeprefix("fine-full-")
    gen = int(number) if number.isdecimal() else number
    verify_record(d, gen)
    grid, layers, cells, links, ids, max_sq, unit, xyz = model
    u = load_field(path, d)
    require(np.all(u[:, 1] == 0), "out of plane movement")
    control, raw, sampled, scale = enclosure(u[:, [0, 2]], grid, layers, cells, links)
    low = sampled[ids].max(axis=1)
    high, refined = refine(control, raw, low, scale, max_sq, unit)
    floor = math.isqrt(max(low) * 10**24) // scale
    peak = max(high)
    upper = corrected(peak, 16 * scale)
    gap = d["all_five"]["gap_mm"] * 10**9
    require(floor <= gap <= floor + 1 and floor <= upper, "different sample peak")
    peak_report = certify(control, low, high, scale, selective=selective)
    check_witness(peak_report, u[:, [0, 2]], layers, cells, links, xyz)
    require(
        floor <= peak_report["nominal_floor_pm"] <= peak_report["nominal_ceil_pm"]
        and peak_report["rounded_mesh_ceil_pm"] <= upper,
        "inconsistent peak bounds",
    )
    terminal = d["full"]["source"]["generation"] == "final"
    threshold = math.isqrt(max_sq * 10**20) // unit
    verdict = None
    if terminal:
        exceeded = [
            i + 1
            for i, a in enumerate(low)
            if a * (100 * unit) ** 2 > max_sq * scale**2
        ]
        pending = [
            i + 1
            for i, b in enumerate(high)
            if min(corrected(b, 16 * scale), peak_report["rounded_mesh_ceil_pm"])
            > threshold
            and i + 1 not in exceeded
        ]
        verdict = {
            "within": len(high) - len(pending) - len(exceeded),
            "unresolved": pending,
            "exceeded": exceeded,
        }
    return {
        "source_sha256": sha(path),
        "xz_field_sha256": d["xz_field_sha256"],
        "reference_sha256": sha(REFERENCE),
        "generation": d["full"]["source"]["generation"],
        "gravity": d["full"]["progress"],
        "prisms": len(high),
        "tetrahedra": len(cells) * 2,
        "depth_limit_pm_floor": threshold,
        "measured_pm_floor": floor,
        "initial_pm_ceil": corrected(max(raw), scale),
        "first_split_pm_ceil": upper,
        "peak": peak_report,
        "nominal_attained": max(low) * 16 * 256 == peak,
        "prism_ids_after_first_split": [i + 1 for i, b in enumerate(high) if b == peak],
        "refined": refined,
        "supplemental_1pct": verdict,
        "benchmark_verdict": None,
    }


def selective_report(path, model):
    """Intersect the two enclosures while retaining the original audit unchanged."""
    source = path.with_suffix(".bounds.json")
    original = read(source)
    require(original == assess(path, model), "different original bound")
    alternate = assess(path, model, selective=True)
    require(
        all(
            original[k] == alternate[k]
            for k in original
            if k not in ("peak", "supplemental_1pct")
        ),
        "different displacement or initial enclosure",
    )
    a, b = original["peak"], alternate["peak"]
    lo = max(a["nominal_floor_pm"], b["nominal_floor_pm"])
    hi = min(a["nominal_ceil_pm"], b["nominal_ceil_pm"])
    require(lo <= hi, "disjoint peak bounds")
    return {
        "method": "selective_depth_bisection",
        "source_sha256": original["source_sha256"],
        "bounds_sha256": sha(source),
        "generation": original["generation"],
        "gravity": original["gravity"],
        "peak": b,
        "intersection": {
            "nominal_floor_pm": lo,
            "nominal_ceil_pm": hi,
            "rounded_mesh_ceil_pm": min(
                a["rounded_mesh_ceil_pm"], b["rounded_mesh_ceil_pm"]
            ),
        },
        "benchmark_verdict": None,
    }


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("audits", type=Path, nargs="+")
    cli.add_argument("--check", action="store_true")
    cli.add_argument(
        "--selective",
        action="store_true",
        help="compare selective depth splits with an existing .bounds.json",
    )
    args = cli.parse_args()
    model = setup()
    for path in args.audits:
        out = path.with_suffix(".selective.json" if args.selective else ".bounds.json")
        d = selective_report(path, model) if args.selective else assess(path, model)
        if args.check:
            require(d == read(out), "changed full-width bound")
        else:
            with out.open("x", encoding="utf8", newline="\n") as f:
                print(json.dumps(d, indent=2, allow_nan=False), file=f)
        if args.selective:
            print(path.stem, d["intersection"], d["peak"]["bisections"], flush=True)
            continue
        print(
            path.stem,
            d["measured_pm_floor"],
            d["initial_pm_ceil"],
            d["peak"]["rounded_mesh_ceil_pm"],
            len(d["refined"]),
            flush=True,
        )
