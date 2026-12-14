"""Compare the held full-width solution with the reflected front on the same 1,600 footprints."""

import argparse
import gzip
import hashlib
import json
import math
from pathlib import Path

import numpy as np
from audit_level import HERE, REFERENCE, comparison, sha
from audit_managed import require
from depth_parity import FINE, verify
from fine_envelope import (
    END,
    OUT,
    PAGE,
    PAIRS,
    bounds,
    corrected,
    envelopes,
    integers,
    nets,
    read,
    setup,
    unpack,
)
from fine_half import BASE_MESH, GEOMETRY, encode, geometry, slope_mesh

META = FINE.parent / "depth-history.json"
VECTOR = FINE.parent / "accepted-gravity" / "4096" / "absolute.bin.gz"
REPORT = HERE / "fine-compare.json"
TEMPLATE = HERE / "fine-compare.template.html"
VIEW = HERE / "fine-compare.html"


def held(grid):
    base = slope_mesh(read(GEOMETRY), 2)[0]
    front = geometry()[0]
    require(
        hashlib.sha256(encode(base)).hexdigest() == BASE_MESH
        and front["tetrahedra10"] == base["tetrahedra10"]
        and np.array_equal(np.array(front["nodes"]) * [1, 2, 1], base["nodes"]),
        "unmatched extrusion",
    )
    samples = verify(FINE)
    meta, level = read(META), read(FINE / "level.json")
    raw = gzip.decompress(VECTOR.read_bytes())
    last = meta["steps"][-1]
    require(
        last["step"] == 4096
        and hashlib.sha256(raw).hexdigest() == last["displacement"]
        and meta["reference"] == sha(REFERENCE)
        and meta["mesh"] == BASE_MESH
        and meta["result"] == level["files_sha256"]["result.json"]
        and level["independent_audit_passed"],
        "wrong full-width record",
    )
    fixed = [set(base["node_sets"][k]) for k in ("fixed_x", "fixed_z")]
    free = [(i, k) for i in range(9963) for k, ids in enumerate(fixed) if i not in ids]
    u = np.zeros((9963, 2))
    u[tuple(np.asarray(free).T)] = np.frombuffer(raw, dtype="<f8")
    reference = comparison.load_reference(REFERENCE)
    ids = comparison.sample_nodes(base, reference)
    require(
        all(np.array_equal(u[ids[k]], samples[k]) for k in comparison.DEPTHS),
        "different original samples",
    )
    return u[grid]


def sites(d, grid, cells):
    points = np.rint(np.array(d["xz"]) * 80).astype(int)
    lookup = {tuple(x): i for i, x in enumerate(points)}
    require(len(lookup) == 3321, "unmatched coordinates")
    reverse = np.empty(9963, dtype=int)
    reverse[grid] = np.arange(3321)
    ids = []
    for f, block in zip(d["faces"], cells.reshape(-1, 3, 10), strict=True):
        indices = [lookup[tuple((points[f[i]] + points[f[j]]) // 2)] for i, j in PAIRS]
        require(set(indices) == set(reverse[block].flat), "wrong prism correspondence")
        ids.append(indices)
    return np.array(ids)


def subdivide(control):
    """Bisect the three triangle edges and the two independent depth intervals."""
    aa, bb, cc, ab, bc, ac = (0, 0), (1, 1), (2, 2), (0, 1), (1, 2), (0, 2)
    parts = [(aa, ab, ac), (ab, bb, bc), (ac, bc, cc), (ab, bc, ac)]
    ij = {tuple(sorted((i, j))): k for k, (i, j) in enumerate(PAIRS)}
    children = []
    for part in parts:
        tri = []
        for i, j in PAIRS:
            tri.append(
                sum(
                    control[:, ij[tuple(sorted((x, y)))]]
                    for x in part[i]
                    for y in part[j]
                )
            )
        # Flatten the two thickness nets: any parameter in either half
        # can be compared with any parameter of the second tetrahedron.
        a, b, c = np.stack(tri, axis=1).transpose(2, 0, 1, 3)
        children.append(
            np.stack([4 * a, 2 * (a + b), a + 2 * b + c, 2 * (b + c), 4 * c], axis=2)
        )
    return np.stack(children)


def assess(u, ids, grid, cells, links, max_sq, unit):
    upper, observed, scale = envelopes(u, grid, cells, links)
    low = observed[ids].max(axis=1)
    require(np.all(16 * low <= upper), "local node escaped")
    rows = []
    refined = []
    full = None
    for i, (a, b) in enumerate(zip(low, upper, strict=True)):
        lo = math.isqrt(a * 10**24) // scale
        hi = corrected(b, scale)
        if (100 * hi * unit) ** 2 > max_sq * 10**24 and a * (
            100 * unit
        ) ** 2 <= max_sq * scale**2:
            if full is None:
                values, _ = integers(u)
                full = np.empty((9963, 2), dtype=object)
                full[grid] = values
            section = slice(3 * i, 3 * i + 3)
            control = nets(full, cells[section], links[section])[0]
            child = max(bounds(subdivide(control)))
            require(16 * 16**2 * a <= child <= 16**2 * b, "inconsistent subdivision")
            hi = corrected(child, 16 * scale)
            refined.append(i + 1)
        code = (
            0
            if (100 * hi * unit) ** 2 <= max_sq * 10**24
            else 2
            if a * (100 * unit) ** 2 > max_sq * scale**2
            else 1
        )
        if code == 2:
            require((100 * lo * unit) ** 2 > max_sq * 10**24, "ambiguous display")
        rows.append([lo, hi, code])
    return {
        "measured_pm_floor": max(r[0] for r in rows),
        "rounded_mesh_pm_ceil": max(r[1] for r in rows),
        "nominal_attained": 16 * max(low) == max(upper),
        "refined": refined,
        "within": sum(r[2] == 0 for r in rows),
        "unresolved": [i for i, r in enumerate(rows, 1) if r[2] == 1],
        "exceeded": [i for i, r in enumerate(rows, 1) if r[2] == 2],
    }, rows


def match_held(path, grid, expected):
    raw = path.read_bytes()
    require(hashlib.sha256(raw).hexdigest() == read(META)["result"], "different result")
    frames = json.loads(raw)["frames"]
    require(
        [f["name"] for f in frames]
        == ["initial_equilibrated", "retain_full_gravity_state"],
        "missing held frame",
    )
    for frame in frames:
        values = np.asarray(frame["state"]["displacement_m"])
        require(
            values.shape == (9963, 3)
            and np.all(values[:, 1] == 0)
            and np.array_equal(values[grid][:, :, [0, 2]], expected),
            "different full-width nodal displacement",
        )


def compare(held_result=None):
    d, grid, cells, links, max_sq, unit = setup()
    env = read(OUT)
    ids = sites(d, grid, cells)
    original = held(grid)
    if held_result is not None:
        match_held(held_result, grid, original)
    old, a = assess(original, ids, grid, cells, links, max_sq, unit)
    new, b = assess(
        unpack(d["frames"][-1], "displacement_m"), ids, grid, cells, links, max_sq, unit
    )
    require(
        env["source_sha256"] == sha(PAGE)
        and env["end_sha256"] == sha(END)
        and env["depth_limit_pm_floor"] == math.isqrt(max_sq * 10**20) // unit
        and all(
            new[k] == env["frames"][-1][k]
            for k in ("nominal_attained", "measured_pm_floor", "rounded_mesh_pm_ceil")
        )
        and old["measured_pm_floor"]
        == math.floor(read(META)["steps"][-1]["gap_mm"] * 10**9),
        "inconsistent depth comparison",
    )

    def scores(report):
        return [
            max(report["displacement_sample_relative_L2_per_depth"].values()),
            report["maximum_displacement_error_over_reference_max"],
            report["depth_displacement_variation_over_max"],
        ]

    report = {
        "full_gravity_sha256": sha(FINE / "level.json"),
        "front_envelope_sha256": sha(OUT),
        "depth_limit_pm_floor": env["depth_limit_pm_floor"],
        "single": old,
        "reflected": new,
        "scores": [
            scores(read(FINE / "level.json")),
            scores(read(END)["reflected_diagnostic_only"]),
        ],
        "benchmark_verdict": None,
    }
    xy = np.rint(np.array(d["xz"]) * 80).astype(int)
    rows = [
        [*(xy[f].flatten().tolist()), *x, *y]
        for f, x, y in zip(d["faces"], a, b, strict=True)
    ]
    return report, rows


def render(report, rows):
    require(read(REPORT) == report, "different comparison")
    require(
        report["single"]["exceeded"] == [157, 158, 159]
        and report["reflected"]["within"] == len(rows) == 1600
        and report["depth_limit_pm_floor"] == 124415391,
        "review the map description",
    )
    template = TEMPLATE.read_text(encoding="utf8")
    body = json.dumps([report, rows], allow_nan=False, separators=(",", ":"))
    require(template.count("@@RESULTS@@") == 1 and "<" not in body, "invalid embedding")
    return template.replace("@@RESULTS@@", body).encode()


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--check", action="store_true")
    cli.add_argument("--held-result", type=Path)
    args = cli.parse_args()
    result, rows = compare(args.held_result)
    if not args.check:
        with REPORT.open("x", encoding="utf8", newline="\n") as f:
            print(json.dumps(result, indent=2, allow_nan=False), file=f)
    body = render(result, rows)
    if args.check:
        require(VIEW.read_bytes() == body, "different map")
    else:
        with VIEW.open("xb") as f:
            f.write(body)
    print(result["single"], result["reflected"])
