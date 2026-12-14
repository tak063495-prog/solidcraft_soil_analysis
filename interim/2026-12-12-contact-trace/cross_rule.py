"""Hold d6 displacements fixed and reapply the P8 rule to split C-02 errors."""

import argparse
import csv
import math
from pathlib import Path

import numpy as np
from pressure_report import TOL
from probe_history import (
    COUNT,
    D6,
    HERE,
    NAMES,
    P8_FORCE,
    REPORTS,
    digest,
    geometry,
    indices,
    load,
    recover,
    sources,
    trace,
    write,
)
from traction_history import arrays
from traction_replay import P8, active_rule, balance, balance_inputs, integrate

PROBES = "f2e01b39aa14a9f8c0b1af68c5df04a5b8e736ac46f317397e50d42350abf5f4"


def separation(a, c, b):
    """Split the vector first. Retain cancellation in both squared terms."""
    x, y = a - c, c - b
    total = a - b

    def dot(u, v):
        return np.sum(u * v, axis=-1)

    direct = dot(total, total)
    left, right = dot(x, total), dot(y, total)
    scale = np.maximum(np.abs(left) + np.abs(right), direct)
    if not np.all(np.isfinite(scale)) or np.any(
        abs(left + right - direct) > 32 * np.finfo(float).eps * scale
    ):
        raise ValueError("inconsistent signed contributions")
    return np.column_stack((dot(x, x), dot(y, y), direct, left, right))


def summarize(terms, base):
    xx, yy, zz, xz, yz = map(math.fsum, terms.T)
    denom = math.hypot(*base.ravel())
    return {
        "displacement_m3": math.sqrt(xx),
        "quadrature_m3": math.sqrt(yy),
        "total_m3": math.sqrt(zz),
        "reference_m3": denom,
        "relative": math.sqrt(zz) / denom if denom else None,
        "displacement_share": xz / zz if zz else None,
        "quadrature_share": yz / zz if zz else None,
    }


def residual(load, before, fixed, scale):
    """Separate two face directions and all remaining free coordinates."""
    a = before[:, 0] + load
    b = before[:, 1] - load
    parts = [
        np.sqrt(np.sum(a[:, :, axes] ** 2 + b[:, :, axes] ** 2, axis=(1, 2))) / scale
        for axes in (slice(0, 2), slice(2, 3))
    ]
    total = balance(load, before, fixed, scale)
    np.testing.assert_allclose(
        np.hypot(np.hypot(*parts), fixed / scale), total, rtol=1e-14, atol=0
    )
    return np.column_stack((total, *parts, fixed / scale))


def peak(series, ids):
    values = series[ids]
    k = int(values.argmax())
    return {
        "max": float(values[k]),
        "increment": int(ids[k]) + 1,
        "over": int(np.count_nonzero(values >= TOL)),
    }


def side_data(g, side, active, solved, clock, records, stop):
    full, _, initial, ids, other, ix, xy, hashes = sources(g, side)
    np.testing.assert_array_equal(full[:, :2], clock)
    anchors = indices(clock) - 1
    mask = np.zeros(COUNT, dtype=bool)
    mask[anchors] = True
    original = load(HERE / "traction-history.json")["sides"][side]["source"]
    if hashes != original["hashes"]:
        raise ValueError("different P8 input")
    actual = arrays(active / side / "active.npz", original["rules"]["active"]["sha256"])
    prior = actual["signed"]
    ref, fields, reference = recover(
        side, solved, clock, ~np.isnan(g.constraint), initial.reshape(COUNT, -1), stop
    )
    np.testing.assert_allclose(
        reference[anchors], ref["signed_area_integral"][:, :2], atol=1e-13, rtol=0
    )
    np.testing.assert_allclose(
        prior[anchors], records["signed_area_integral"][:, :2], atol=1e-13, rtol=0
    )
    grid = arrays(P8 / side / "slip.npz", hashes["slip.npz"])
    shape, _ = active_rule(grid["position"][:, :2], grid["parent"], grid["weight"], ix)
    np.testing.assert_allclose(shape @ xy, grid["position"][:, :2], rtol=0, atol=2e-14)
    result, _ = integrate(
        trace(fields, ids, other), shape, {"p8": grid["weight"]}, mask, stop=stop
    )
    forces, transfer, counts = result["p8"]
    errors = residual(forces, *balance_inputs(g, full, fields, ids, other))
    terms = separation(prior, transfer, reference)
    with (HERE / "probe-history.csv").open(encoding="utf8", newline="") as stream:
        samples = [r for r in csv.DictReader(stream) if r["side"] == side]
    np.testing.assert_allclose(
        np.sqrt(terms[:, 2]),
        [float(r["integral_difference_m3"]) for r in samples],
        rtol=1e-14,
        atol=0,
    )
    np.testing.assert_array_equal(
        actual["counts"][:, 2], [int(r["p8_active_sliding"]) for r in samples]
    )
    point_count = counts[:, 2]
    force_names = ("total", "tangential", "normal", "outside")

    def window(ids):
        return {
            "steps": len(ids),
            "integral": summarize(terms[ids], reference[ids]),
            "residual": {
                name: peak(series, ids)
                for name, series in zip(force_names, errors.T, strict=True)
            },
        }

    windows = {"all": np.arange(COUNT), "observed": anchors}
    windows.update(
        {name: np.flatnonzero(clock[:, 0] == i) for i, name in enumerate(NAMES)}
    )
    changed = np.flatnonzero(point_count != actual["counts"][:, 2])
    first = np.flatnonzero(point_count)
    early = {}
    for step in (830, 832, 839, 840):
        j = step - 1
        early[str(step)] = {
            "integral": summarize(terms[j : j + 1], reference[j : j + 1]),
            "p8_active": int(actual["counts"][j, 2]),
            "cross_active": int(point_count[j]),
            "residual": dict(zip(force_names, errors[j].tolist(), strict=True)),
        }
    return {
        "windows": {name: window(ids) for name, ids in windows.items()},
        "early": early,
        "first_cross_sliding": int(first[0]) + 1 if len(first) else None,
        "sliding_counts_changed": len(changed),
        "partitions": int(counts[:, 3].sum()),
    }


def study(active, solved, stop):
    from compare_wet_joint_quadrature import references

    if not __debug__:
        raise ValueError("assertions required")
    probes = HERE / "probe-history.json"
    if (
        digest(probes) != PROBES
        or digest(HERE / "probe-history.csv") != load(probes)["csv_sha256"]
        or digest(D6 / "comparison.json") != REPORTS[6]
        or digest(HERE / "traction-history.json") != P8_FORCE
    ):
        raise ValueError("wrong source archives")
    _, clock, base = references()
    g = geometry()
    return {
        "source": PROBES,
        "tolerance": TOL,
        "sides": {
            s: side_data(g, s, active, solved, clock, r, stop) for s, r in base.items()
        },
    }


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    for key in ("active", "solved", "output"):
        cli.add_argument(key, type=Path)
    cli.add_argument("--check", action="store_true")
    args = cli.parse_args()
    data = study(args.active, args.solved, args.output.with_suffix(".stop"))
    write(data, args.output, args.check)
    for side, row in data["sides"].items():
        print(side, row["windows"]["all"])
