"""Select the independently solved full-width Griffiths deck and check all 661 vertical edges."""

import argparse
import json
import math
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "2026-12-12-griffiths-levels"))
from fine_half import PIN, encode, geometry
from full_envelope import assess, setup
from full_errors import FULL, build, load_field, positions, read, require, sha


def edges(mesh, ids):
    # Reference positions must be actual vertical Tet10 edges in each slab.
    pairs = ((0, 1), (1, 2), (0, 2), (0, 3), (1, 3), (2, 3))
    found = set()
    for t in mesh["tetrahedra10"]:
        for k, (i, j) in enumerate(pairs, 4):
            a, b = sorted([t[i], t[j]])
            found.add((a, t[k], b))
    for start in (0, 2):
        for i, j, k in ids[start : start + 3].T:
            require((min(i, k), j, max(i, k)) in found, "incomplete quadratic edge")


def upper_ratio(numer, denom):
    # Round upward, never use a rounded metric for the pass decision.
    unit = 10**10
    return (1 + math.isqrt(numer * unit**2 // denom)) / unit


def continuous(values, target):
    """Exact integer control polygons for stored binary64 values on the two slabs."""
    require(
        values.shape == (5, len(target), 2) and target.shape == (len(target), 2),
        "wrong shape",
    )
    rows = np.concatenate([target[None], values])
    require(np.isfinite(rows).all(), "nonfinite displacement")
    parts = [float(x).as_integer_ratio() for x in rows.flat]
    scale = max(v for _, v in parts)
    scaled = np.array([a * (scale // b) for a, b in parts], dtype=object).reshape(
        rows.shape
    )
    ref = scaled[0]
    residual = scaled[1:] - ref
    ref_norm = np.sum(ref * ref, axis=1)
    total, peak = int(sum(ref_norm)), int(max(ref_norm))
    require(total > 0, "empty reference")
    l2 = point = integral = 0
    for s in (0, 2):
        a, m, b = residual[s : s + 3]
        # Twice the quadratic Bernstein coefficients. The squared norm of
        # each curve and its full 661-vector are bounded by the control hull.
        c = 4 * m - a - b
        x, y, z = 2 * a, c, 2 * b
        for v in (x, y, z):
            sq = np.sum(v * v, axis=1)
            l2 = max(l2, int(sum(sq)))
            point = max(point, int(max(sq)))
        # Exact Bernstein Gram integral times 30, slab thickness 1/2.
        integral += int(
            np.sum(
                6 * x * x + 4 * y * y + 6 * z * z + 6 * x * y + 2 * x * z + 6 * y * z
            )
        )
    return {
        "all_depths_relative_l2_upper": upper_ratio(l2, 4 * total),
        "all_depths_peak_relative_to_reference_max_upper": upper_ratio(point, 4 * peak),
        "integrated_relative_l2": math.sqrt(integral / (240 * total)),
        "within_limits": l2 * 400 <= 4 * total and point * 100 <= 4 * peak,
    }


def prepare(output):
    cases = build(full=True)["cases"]
    # Preserve the original three-section result even if the refined mesh passes.
    one, two = (cases[k]["metrics"] for k in ("one", "full"))
    require(not one["depth_variation_passed"], "unexpected one-layer baseline")
    require(
        two["five_percent_verdict"] == "pass"
        and two["maximum_displacement_error_passed"]
        and two["depth_variation_passed"],
        "two-layer benchmark outside limits",
    )
    mesh = geometry()[1]
    ref, grid, sites, _ = positions(mesh)
    ids = grid[:, sites]
    edges(mesh, ids)
    u = load_field(FULL, read(FULL))
    check = continuous(u[ids][:, :, [0, 2]], np.array(ref["displacement_xz_m"]))
    require(check["within_limits"], "intermediate depths not verified")
    bounds = assess(FULL, setup())
    require(
        bounds == read(FULL.with_suffix(".bounds.json"))
        and bounds["supplemental_1pct"]
        == {"within": 1600, "exceeded": [], "unresolved": []},
        "unverified interior depth variation",
    )
    report = {
        "one_layer": one,
        "two_layers": two,
        "vertical_edges": 2 * len(sites),
        "continuous": check,
        "prisms": bounds["prisms"],
        "depth_upper_pm": bounds["peak"]["rounded_mesh_ceil_pm"],
        "depth_limit_pm_floor": bounds["depth_limit_pm_floor"],
        "safety_factor": None,
        "spatial_convergence": None,
    }
    output = output.resolve()
    files = {"mesh.json": encode(mesh)}
    for name, output_name in (("case", "stages"), ("ground", "ground")):
        src = HERE / f"griffiths-{name}.json"
        require(sha(src) == PIN[f"inputs/{name}.json"], "case changed")
        files[output_name + ".json"] = src.read_bytes()
    output.mkdir()
    for filename, body in files.items():
        (output / filename).write_bytes(body)
    report["sha256"] = {name: sha(output / name) for name in files}
    with (output / "accuracy.json").open("x", encoding="utf8", newline="\n") as stream:
        json.dump(report, stream, allow_nan=False, indent=2)
        stream.write("\n")
    print(check)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output", type=Path)
    if not __debug__:
        parser.error("enable assertions")
    prepare(parser.parse_args().output)
