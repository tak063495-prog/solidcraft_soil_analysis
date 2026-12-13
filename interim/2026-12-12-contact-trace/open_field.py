"""Bound continuous slip-field differences during common fully open windows."""

import argparse
from fractions import Fraction
from pathlib import Path

import numpy as np
from contact_travel import UNIT, ceil_sqrt, coefficients
from duffy_pair import accepted
from normal_paths import sources
from normal_rational import split
from pressure_exact import check_layout
from pressure_report import HASHES, HERE, digest, geometry, load, write

SCALE = 1 << 44
RATIO = 1 << 19
PAIRS = (("p8", 6), (4, 5), (5, 6), (4, 6))


def restrict(values, depth):
    # Shape (face, path, component, coefficient). Each cast rounds down
    # by <1 unit at the root and once per subdivision.
    cells = np.asarray(values)
    if (
        cells.dtype != np.int64
        or cells.shape != (2, 4, 3, 15)
        or not 0 <= depth <= 6
        or cells.min() < -(1 << 40)
        or cells.max() > 1 << 40
    ):
        raise ValueError("unsupported coefficient range or shape")
    maps = split().astype(np.int64).transpose(0, 2, 1)
    for _ in range(depth):
        # Nonnegative weights with row sum 16, so the restriction fits i64.
        cells = ((cells.reshape(-1, 1, 12, 15) @ maps) >> 4).reshape(-1, 4, 3, 15)
    return cells


def term(start, end, i, j, width, compressed=False):
    """Per cell, bound the two components of the difference of closed travel."""
    a, b = start[:, i], start[:, j]
    c, d = end[:, i], end[:, j]
    x, y = c - a, d - b
    # x and y each have a symmetric interval radius of width.
    different = abs(x[:, :2] - y[:, :2]).max(axis=2) + 2 * width
    if compressed:
        return different
    left, right = a[:, 2], b[:, 2]
    new, other = c[:, 2], d[:, 2]
    # Each duration is a function of the two endpoint gaps. A uniform
    # perturbation eps of a linear history moves its zero at most eps/|slope|.
    eps = (
        np.maximum(abs(left - right).max(axis=1), abs(new - other).max(axis=1)) + width
    )
    lower = np.zeros(len(a), dtype=np.int64)
    for change in (x[:, 2], y[:, 2]):
        lower = np.maximum(
            lower, np.maximum(change.min(axis=1), -change.max(axis=1)) - width
        )
    # Limit before scaling so even a vanishing physical slope is safe.
    bottom = np.maximum(1, lower)
    ratio = np.where(
        lower > eps, (np.minimum(eps, lower) * RATIO + bottom - 1) // bottom, RATIO
    )
    at_start = np.minimum(left.min(axis=1), right.min(axis=1))
    at_end = np.minimum(new.min(axis=1), other.min(axis=1))
    ratio[(at_start >= 0) & (at_end >= 0)] = 0
    # Either expansion is valid. Retain the smaller coefficient separately
    # for each component. Each operand before multiplying by RATIO is <2^42.
    travel = np.minimum(abs(x[:, :2]).max(axis=2), abs(y[:, :2]).max(axis=2)) + width
    result = different + (travel * ratio[:, None] + RATIO - 1) // RATIO
    both_open = (
        np.maximum.reduce([v.max(axis=1) for v in (left, right, new, other)]) + width
        < 0
    )
    result[both_open] = 0
    return result


def magnitude(upper, box):
    if any(lo > hi for lo, hi in box):
        raise ValueError("invalid reference interval")
    # Area of each cell is 1/n m². Sum squares in arbitrary precision.
    square = [int(x) ** 2 + int(y) ** 2 for x, y in upper]
    l2 = Fraction(sum(square), len(upper) * SCALE**2)
    ref = Fraction(sum(max(0, lo, -hi) ** 2 for lo, hi in box), UNIT**2)
    return {
        "l2_upper_1e-15_m2": ceil_sqrt(l2 * 10**30),
        "pointwise_upper_1e-15_m": ceil_sqrt(Fraction(max(square) * 10**30, SCALE**2)),
        "relative_l2_upper_ppb": ceil_sqrt(l2 / ref * 10**18) if ref else None,
        "within_one_per_mille": l2 * 10**6 <= ref if ref else None,
    }


def strict_open(p):
    """Rule out even isolated zero-gap points before dropping an open interval."""
    for level in range(7):
        p = p[p.max(axis=1) >= 0]
        if not len(p):
            return True
        if level == 6 or np.any(p[:, [0, 4, 14]] >= 0):
            return False
        p = (p @ split().transpose(0, 2, 1)).reshape(-1, 15)
    return False


def reduced(inputs, ids, other, ix, stop):
    """Collapse only consecutive, globally certified closed or open steps."""
    prior = None
    first = 0
    keep = {}
    for step, values in enumerate(zip(*inputs, strict=True), 1):
        if step % 128 == 1 and stop.exists():
            raise InterruptedError("stopped during displacement classification")
        coeffs = [coefficients(v, ids, other, ix) for v in values]
        kinds = {r[-1] for r in coeffs}
        mode = (
            "closed"
            if kinds <= {"compression", "zero"}
            else "open"
            if kinds == {"open"}
            else "mixed"
        )
        if mode == "open" and any(not strict_open(c[:, 2]) for c, _, _ in coeffs):
            raise ValueError("open interval may include zero gap")
        if mode != prior:
            first = step
        if mode != "mixed" and step > first + 1:
            del keep[step - 1]
        # Keep the first and last samples of each pure segment. Root
        # quantization and each subsequent split add at most one unit.
        block = np.stack([c * SCALE // den for c, den, _ in coeffs], axis=1)
        if any(abs(x) > 1 << 40 for x in block.flat):
            raise ValueError("coefficient overflow")
        keep[step] = (mode, block.astype(np.int64))
        prior = mode
    return keep


def assess(keep, paths, windows, depth, stop, *, snapshot=None):
    out = {f"{a}_{b}": [] for a, b in PAIRS}
    cells = 2 * 4**depth
    bounds = {k: np.zeros((cells, 2), dtype=np.int64) for k in out}
    origin = np.zeros((cells, 4, 3, 15), dtype=np.int64)
    before = "closed"
    previous = 0
    for step, (kind, data) in keep.items():
        if stop.exists():
            raise InterruptedError("stopped before next interval")
        if (
            step > 4156
            or step <= previous
            or (
                step > previous + 1
                and not (kind == before and kind in ("open", "closed"))
            )
        ):
            raise ValueError("invalid condensed path")
        current = restrict(data, depth)
        if kind != "open" or before != "open":
            for a, b in PAIRS:
                key = f"{a}_{b}"
                # One contribution is <2^44 and at most 4156 are added.
                bounds[key] += term(
                    origin,
                    current,
                    paths.index(a),
                    paths.index(b),
                    depth + 1,
                    kind == before == "closed",
                )
                if kind == "open":
                    row = windows[b][len(out[key])]
                    if row["first"] != step:
                        raise ValueError("opening mismatch")
                    result = magnitude(bounds[key], row["continuous_box"])
                    out[key].append({"first": step, "last": row["last"], **result})
                    if snapshot is not None:
                        snapshot[f"{key}_{step}"] = bounds[key].copy()
        if (
            before == "open"
            and kind != "open"
            and windows[6][len(out["5_6"]) - 1]["last"] != step - 1
        ):
            raise ValueError("different opening endpoint")
        before, origin, previous = kind, current, step
    if previous != 4156 or any(len(v) != len(windows[6]) for v in out.values()):
        raise ValueError("incomplete comparison")
    return out


def run(four, five, six, work, archive, depth, check, maps=None):
    stop = work / "stop"
    g = geometry()
    paths = ["p8", 4, 5, 6]
    refs = {n: archive / f"travel-{n}-9.json" for n in paths}
    result = {
        "depth": depth,
        "cells": 2 * 4**depth,
        "inputs": {str(n): digest(f) for n, f in refs.items()},
        "sides": {},
        "full_history_relative_upper": None,
    }
    stored = {}
    for side in HASHES:
        if stop.exists():
            raise InterruptedError("stop requested")
        clock, _, u, ids, other, ix, *_ = sources(g, side)
        check_layout(g, ids, other, ix)
        inputs = [u]
        windows = {}
        for n, folder in zip(paths, (None, four, five, six), strict=True):
            ref = load(refs[n])
            record = (
                HERE / "traction-history.json"
                if n == "p8"
                else folder / side / "record.json"
            )
            case = ref["sides"][side]
            if (
                ref["shear_depth"] != n
                or ref["depth"] != 9
                or ref["units_per_metre"] != UNIT
                or case["record"] != digest(record)
                or case["steps"] != len(clock)
            ):
                raise ValueError("changed fixed trajectory")
            windows[n] = case["windows"]
            if n != "p8":
                inputs.append(accepted(folder, side, ix, n)["u"])
        ranges = [[(x["first"], x["last"]) for x in seq] for seq in windows.values()]
        if not all(v == ranges[0] for v in ranges):
            raise ValueError("different open windows")
        keep = reduced(inputs, ids, other, ix, stop)
        snapshot = {} if maps else None
        groups = assess(keep, paths, windows, depth, stop, snapshot=snapshot)
        if snapshot is not None:
            stored.update({f"{side}_{k}": v for k, v in snapshot.items()})
        result["sides"][side] = {"retained": len(keep), "pairs": groups}
        print(
            side,
            len(keep),
            {k: [r["relative_l2_upper_ppb"] for r in v] for k, v in groups.items()},
            flush=True,
        )
    write(result, archive / f"open-field-{depth}.json", check)
    if maps:
        if maps.exists():
            with np.load(maps, allow_pickle=False) as z:
                if set(stored) != set(z.files):
                    raise ValueError("different map keys")
                for key, field in stored.items():
                    np.testing.assert_array_equal(field, z[key])
        else:
            with maps.open("xb") as stream:
                np.savez_compressed(stream, **stored)


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    for name in ("four", "five", "six", "work", "archive"):
        cli.add_argument(name, type=Path)
    cli.add_argument("--depth", type=int, choices=range(7), default=4)
    cli.add_argument("--maps", type=Path, help="save or verify the per-cell bounds")
    cli.add_argument("--check", action="store_true")
    run(**vars(cli.parse_args()))
