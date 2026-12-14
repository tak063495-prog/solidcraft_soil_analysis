"""Bound between-plane displacement differences on the nominal straight Tet10 prisms."""

import argparse
import json
import math
from itertools import combinations, combinations_with_replacement

import numpy as np
from audit_level import HERE, REFERENCE, comparison, sha
from audit_managed import require
from fem_reference import EDGES
from fine_cost import END
from fine_history import PAGE, embedded, geometry, layout, read, unpack

OUT = HERE / "fine-envelope.json"
PAIRS = tuple(combinations_with_replacement(range(3), 2))


def integers(v):
    """Find a common dyadic denominator without rounding the stored vectors."""
    a = np.asarray(v, dtype=float)
    require(np.isfinite(a).all(), "nonfinite vector")
    pairs = [float(f).as_integer_ratio() for f in a.flat]
    scale = max(d for n, d in pairs)
    return np.array([n * (scale // d) for n, d in pairs], dtype=object).reshape(
        a.shape
    ), scale


def check_domain(xyz, nominal, cells):
    # Check the coordinate allowance without floating-point subtraction.
    raw, scale = integers(xyz)
    require(
        abs(80 * raw - nominal.astype(object) * scale).max() * 10**15 <= 5 * 80 * scale,
        "excessive node rounding",
    )
    x, y, z = nominal.T
    require(
        np.all(
            (x >= 0)
            & (z >= 0)
            & (z <= 800)
            & (x + 2 * z <= 2560)
            & (y >= 0)
            & (y <= 40)
        ),
        "point outside slope",
    )
    tet = nominal[cells[:, :4]]
    a, b, c = (tet[:, 1:] - tet[:, 0, None]).transpose(1, 0, 2)
    det = (a * np.cross(b, c)).sum(1)
    require(
        np.ptp(tet, axis=1).max() <= 80
        and det.min() * 16 >= 80**3
        and det.sum() == 110 * 6 * 80**3,
        "invalid affine Jacobian or volume",
    )
    # Internal faces cancel, exterior faces lie on a supporting plane of
    # the convex slope. Positive volumes and total volume fix multiplicity one.
    faces = {}
    for q in cells[:, :4]:
        for f in combinations(q, 3):
            tri = tuple(sorted(f))
            other = next(v for v in q if v not in f)
            faces.setdefault(tri, []).append(other)
    require(all(len(a) in (1, 2) for a in faces.values()), "invalid face count")
    internal = np.array([(*f, *p) for f, p in faces.items() if len(p) == 2])
    a, b, c, d = (nominal[internal[:, 1:]] - nominal[internal[:, 0, None]]).transpose(
        1, 0, 2
    )
    normal = np.cross(a, b)
    require(np.all((normal * c).sum(1) * (normal * d).sum(1) < 0), "folded interior")
    boundary = np.array([f for f, p in faces.items() if len(p) == 1])
    x, y, z = nominal[boundary].transpose(2, 0, 1)
    on_face = np.stack([x == 0, y == 0, y == 40, z == 0, z == 800, x + 2 * z == 2560])
    require(on_face.all(axis=2).any(axis=0).all(), "missing interior face")


def prism_cells(mesh, grid):
    xyz = np.array(mesh["nodes"])
    cells = np.array(mesh["tetrahedra10"])
    require(
        cells.shape == (4800, 10)
        and np.array_equal(cells[:, :4], mesh["tetrahedra"])
        and np.unique(cells).size == len(xyz)
        and np.array_equal(np.sort(grid.ravel()), np.arange(len(xyz))),
        "wrong front mesh",
    )
    # The source mesh represents straight edges with rounded midpoints.
    nominal = np.rint(80 * xyz).astype(np.int64)
    check_domain(xyz, nominal, cells)
    require(
        len(np.unique(nominal, axis=0)) == len(xyz)
        and np.array_equal(
            nominal[grid, 1], np.broadcast_to(np.arange(3)[:, None] * 20, grid.shape)
        ),
        "wrong nominal coordinates",
    )
    for j, (p, q) in enumerate(EDGES, 4):
        require(
            np.array_equal(
                2 * nominal[cells[:, j]], nominal[cells[:, p]] + nominal[cells[:, q]]
            ),
            "nonlinear nominal edge",
        )
    # At any common plane coordinate lambda, a tetrahedron in a prism
    # spans one interval. Only one projected vertex has an upper and lower copy.
    links = []
    for block in cells.reshape(-1, 3, 10):
        points = nominal[block[:, :4]]
        sites = sorted({(x, z) for x, y, z in points.reshape(-1, 3)})
        require(len(sites) == 3, "invalid projected triangle")
        starts, ends, slots = [], [], []
        for tet in points:
            indices = []
            for x, z in sites:
                hits = sorted(
                    (y, i) for i, (u, y, v) in enumerate(tet) if (x, z) == (u, v)
                )
                require(len(hits) in (1, 2), "tetrahedron misses a vertex")
                indices.append([hits[0][1], hits[-1][1]])
            slots.append(indices)
            starts.append(tuple(tet[a, 1] for a, b in indices))
            ends.append(tuple(tet[b, 1] for a, b in indices))
        require(
            sorted(starts + [(40, 40, 40)]) == sorted(ends + [(0, 0, 0)])
            and set(np.unique(points[:, :, 1])) == {0, 40}
            and all(sum(b) - sum(a) == 40 for a, b in zip(starts, ends, strict=True)),
            "incomplete depth intervals",
        )
        links.extend(slots)
    return cells, np.array(links)


def nets(u, cells, links):
    """Integer controls in units of 1/(4*scale), triangle x thickness."""
    v = u[cells]
    b = np.empty((len(v), 4, 4, 2), dtype=object)
    for i in range(4):
        b[:, i, i] = 2 * v[:, i]
    for k, (i, j) in enumerate(EDGES, 4):
        b[:, i, j] = b[:, j, i] = 4 * v[:, k] - v[:, i] - v[:, j]
    result = []
    idx = np.arange(len(v))
    for i, j in PAIRS:
        a, c = links[:, i].T
        d, e = links[:, j].T
        result.append(
            np.stack(
                (2 * b[idx, a, d], b[idx, a, e] + b[idx, c, d], 2 * b[idx, c, e]),
                axis=1,
            )
        )
    return np.stack(result, axis=1).reshape(-1, 3, 6, 3, 2)


def squares(v):
    return v[..., 0] ** 2 + v[..., 1] ** 2


def bounds(n):
    # The weights of the six triangle controls coincide for both points.
    # The two thickness parameters are independent, even inside one cell.
    return np.maximum.reduce(
        [
            squares(n[:, i, :, :, None, :] - n[:, j, :, None, :, :]).max(axis=(1, 2, 3))
            for i, j in combinations_with_replacement(range(n.shape[1]), 2)
        ]
    )


def envelopes(values, grid, cells, links):
    values, scale = integers(values)
    require(
        abs(values).max() * 64 <= scale,
        "nodal magnitude exceeds gradient allowance",
    )
    u = np.empty((9963, 2), dtype=object)
    u[grid] = values
    upper = bounds(nets(u, cells, links))
    sampled = np.maximum.reduce([squares(values[i] - values[j]) for i, j in PAIRS])
    return upper, sampled, scale


def setup():
    d = embedded(PAGE)
    last = d["frames"][-1]
    audit = read(END)
    require(
        d["terminal"]
        and last["source"] == "final"
        and last["audit_sha256"] == sha(END)
        and audit["reflected_assembly"]["force_passed"],
        "need verified full gravity",
    )
    front, full = geometry()
    g, _ = layout(full)
    # Full and half node numbers may differ: match by coordinates.
    order = {tuple(p): i for i, p in enumerate(front["nodes"])}
    grid = np.array([order[tuple(full["nodes"][i])] for i in g[:3].flat]).reshape(3, -1)
    cells, links = prism_cells(front, grid)
    reference = comparison.load_reference(REFERENCE)
    ref, unit = integers(reference["displacement_xz_m"])
    max_sq = max(squares(ref))
    return d, grid, cells, links, max_sq, unit


def history():
    d, grid, cells, links, max_sq, unit = setup()
    series = []
    for frame in d["frames"]:
        upper, sampled, scale = envelopes(
            unpack(frame, "displacement_m"), grid, cells, links
        )
        site = int(sampled.argmax())
        low = sampled[site]
        high = max(upper)
        require(16 * low <= high, "enclosure missed a node")
        limit = corrected(high, scale)
        terminal = frame["source"] == "final"
        series.append(
            {
                "source": frame["source"],
                "progress": frame["progress"],
                "node": d["reference"][site] or None,
                "xz_m": d["xz"][site],
                "measured_pm_floor": math.isqrt(low * 10**24) // scale,
                "nominal_pm_ceil": limit - 2,
                "rounded_mesh_pm_ceil": limit,
                "nominal_attained": 16 * low == high,
                "prism_ids_at_upper": [
                    int(i + 1) for i in np.flatnonzero(upper == high)
                ],
                "within_depth_limit": (100 * limit * unit) ** 2 <= max_sq * 10**24
                if terminal
                else None,
            }
        )
    result = series[-1]
    audit = read(END)
    require(
        result["nominal_attained"]
        and result["node"] == 102
        and result["measured_pm_floor"]
        <= audit["all_five"]["gap_mm"] * 10**9
        <= result["nominal_pm_ceil"],
        "different recorded depth maximum",
    )
    return {
        "source_sha256": sha(PAGE),
        "end_sha256": sha(END),
        "reference_sha256": sha(REFERENCE),
        "prisms": len(upper),
        "tetrahedra": len(cells),
        "depth_limit_pm_floor": math.isqrt(max_sq * 10**20) // unit,
        "frames": series,
        "independent_full_width_solve": False,
        "benchmark_verdict": None,
    }


def corrected(square, scale):
    # One pm = 10^-12 m. A 2 pm allowance covers rounding of the
    # coordinates on the nominal straight mesh. See FINE_ENVELOPE.ja.md.
    v = square * 10**24
    a = math.isqrt(v) // (4 * scale)
    return a + int((4 * scale * a) ** 2 < v) + 2


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--check", action="store_true")
    args = cli.parse_args()
    report = history()
    if args.check:
        require(read(OUT) == report, "different continuous bounds")
    else:
        with OUT.open("x", encoding="utf8", newline="\n") as stream:
            print(json.dumps(report, indent=2, allow_nan=False), file=stream)
    print(report["depth_limit_pm_floor"], report["frames"][-1])
