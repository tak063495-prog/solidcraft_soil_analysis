"""Integrate the held Tet10 displacement about its depth mean on nominal prisms."""

import argparse
import json
import math
from functools import lru_cache
from itertools import combinations_with_replacement

import numpy as np
from audit_level import HERE, sha
from audit_managed import require
from fine_compare import META, held
from fine_envelope import END, PAIRS, integers, nets, setup, unpack
from fine_half import correspondence, geometry
from fine_history import read
from full_check import load_field, verify_record

FULL = HERE / "fine-full-end.json"
OUTPUT = HERE / "depth-variance.json"
UNIT = math.factorial(8)
CUBIC = tuple(combinations_with_replacement(range(3), 3))


def triangle(indices):
    # Area-normalized integral of a barycentric monomial times 8!.
    return (
        2
        * (UNIT // math.factorial(2 + len(indices)))
        * math.prod(math.factorial(indices.count(i)) for i in range(3))
    )


@lru_cache(maxsize=1)
def moments():
    # Degree-two Bernstein functions on the unit thickness interval.
    depth = np.array([[6, 3, 1], [3, 4, 3], [1, 3, 6]], object)  # denominator 30
    multipliers = [1 if i == j else 2 for i, j in PAIRS]
    blocks = []
    collapse = np.zeros((3, 6, 10), object)
    for k in range(3):
        m = np.empty((6, 6), object)
        for i, a in enumerate(PAIRS):
            collapse[k, i, CUBIC.index(tuple(sorted((*a, k))))] = multipliers[i]
            for j, b in enumerate(PAIRS):
                m[i, j] = multipliers[i] * multipliers[j] * triangle(a + b + (k,))
        blocks.append(np.kron(m, depth))
    mean = np.array([[triangle(a + b) for b in CUBIC] for a in CUBIC], object)
    return blocks, collapse.reshape(18, 10), mean


def squared(v, m):
    """Quadratic form per prism and displacement component, in Python integers."""
    return ((v.transpose(0, 2, 1) @ m) * v.transpose(0, 2, 1)).sum(axis=2)


def integrate(control, axis, scale):
    # Each tetrahedron covers a depth proportional to one projected
    # barycentric coordinate. Order those slots independently per prism.
    n, layers, cells, terms, depth, components = control.shape
    require(
        n > 0
        and layers in (1, 2)
        and (cells, terms, depth, components) == (3, 6, 3, 2)
        and control.dtype == object
        and scale > 0
        and axis.shape == (n, 3)
        and np.all(np.sort(axis, axis=1) == np.arange(3)),
        "wrong prism layout",
    )
    blocks, collapse, mean = moments()
    order = np.argsort(axis, axis=1)
    index = np.arange(n)
    total = np.zeros((n, 2), object)
    linear = np.zeros((n, 3, 6, 2), object)
    for slab in range(layers):
        for k, block in enumerate(blocks):
            col = control[index, slab, order[:, k]]
            total += squared(col.reshape(n, 18, 2), block)
            linear[:, k] += col.sum(axis=2)
    # The integral of each depth Bernstein function is 1/3. The
    # depth mean is cubic on the triangle after the length factor.
    projected = collapse.T @ linear.reshape(n, 18, 2)
    total *= 3 * layers
    bias = squared(projected, mean) * 10
    spread = total - bias
    require(min(spread.flat) >= 0, "negative variance")
    return total, bias, spread, UNIT * 90 * layers**2 * (4 * scale) ** 2


def layout(front, cells, links):
    doubled = links[:, :, 0] != links[:, :, 1]
    require(np.all(doubled.sum(axis=1) == 1), "ambiguous thickness coordinate")
    axis = doubled.argmax(axis=1).reshape(-1, 3)
    xyz = np.rint(np.asarray(front["nodes"]) * 80).astype(np.int64)
    tri = cells[::3, :4]
    projected = xyz[np.take_along_axis(tri, links[::3, :, 0], axis=1)][:, :, [0, 2]]
    u, v = (projected[:, 1:] - projected[:, 0, None]).transpose(1, 0, 2)
    weights = abs(u[:, 0] * v[:, 1] - u[:, 1] * v[:, 0])
    require(
        len(weights) == 1600
        and min(weights) > 0
        and sum(map(int, weights)) == 2 * 80**2 * 220,
        "wrong total footprint",
    )
    return axis, weights.astype(object)


def interval(n, d):
    """Outward rounding to integer picometres."""
    k = math.isqrt(n * 10**24 // d)
    return [k, k + int(k * k * d != n * 10**24)]


def assess(slabs, cells, links, axis, weights):
    raw, scale = integers(slabs)
    control = np.stack([nets(v, cells, links) for v in raw], axis=1)
    total, bias, scatter, d = integrate(control, axis, scale)
    denom = sum(weights) * d

    def measure(rows):
        x, z = weights @ rows
        return {k: interval(v, denom) for k, v in (("x", x), ("z", z), ("xz", x + z))}

    per = scatter.sum(axis=1)
    worst = per.argmax()
    report = {
        "total_pm": measure(total),
        "depth_mean_pm": measure(bias),
        "scatter_pm": measure(scatter),
        "largest_local_rms_pm": interval(per[worst], d),
        "largest_local_prism": int(worst) + 1,
        "local_rms_ceil_pm": [interval(v, d)[1] for v in per],
    }
    return report, per, d


def build():
    history, grid, cells, links, _, _ = setup()
    front, full = geometry()
    layers = correspondence(front, full)
    axis, weights = layout(front, cells, links)
    report = read(FULL)
    verify_record(report, "end")
    require(
        report["full"]["source"]["generation"] == "final",
        "missing full-width held result",
    )
    independent = load_field(FULL, report)[:, [0, 2]]

    def slab(u):
        result = np.empty((9963, 2))
        result[grid] = u
        return result

    original = slab(held(grid))
    half = slab(unpack(history["frames"][-1], "displacement_m"))
    result = {
        "footprints": 1600,
        "area_m2": 220,
        "sources": {"one": sha(META), "reflected": sha(END), "full": sha(FULL)},
    }
    measures = {}
    for name, fields in (
        ("one", [original]),
        ("reflected", [half, half]),
        ("full", [independent[i] for i in layers]),
    ):
        result[name], v, d = assess(fields, cells, links, axis, weights)
        measures[name] = (v, d)
    a, q = measures["one"]
    b, r = measures["full"]
    result["one_to_full"] = {
        "decreased": int(sum(a * r > b * q)),
        "equal": int(sum(a * r == b * q)),
        "increased": int(sum(a * r < b * q)),
    }
    return result


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--check", action="store_true")
    args = cli.parse_args()
    data = build()
    raw = (json.dumps(data, indent=2, allow_nan=False) + "\n").encode()
    if args.check:
        require(
            OUTPUT.read_bytes().replace(b"\r\n", b"\n") == raw, "changed depth moments"
        )
    else:
        with OUTPUT.open("xb") as stream:
            stream.write(raw)
    for key in ("one", "reflected", "full"):
        print(key, {k: v for k, v in data[key].items() if k != "local_rms_ceil_pm"})
    print(data["one_to_full"])
