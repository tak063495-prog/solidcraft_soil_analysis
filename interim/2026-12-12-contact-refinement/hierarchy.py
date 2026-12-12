"""Check how the displacement corrections change between three solved rules."""

import argparse
import json
from pathlib import Path

import numpy as np
from compare import audit_record
from response import (
    HISTORY,
    P8,
    TILES,
    WIDTH,
    arrays,
    distances,
    norm,
    read,
    references,
    require,
    sha,
    surface,
)


def summarize(first, second, total):
    details = {
        key: distances(values)
        for key, values in (
            ("coarse_first", first),
            ("first_second", second),
            ("coarse_second", total),
        )
    }
    # The three edges come from the same free-DOF vector space at each step.
    require(
        np.all(
            (abs(first - second) <= total + 1e-18) & (total <= first + second + 1e-18)
        ),
        "incompatible displacement distances",
    )
    x = float(norm(first))
    y = float(norm(second))
    z = float(norm(total))
    growing = np.flatnonzero(second > first)
    return {
        "distances": details,
        "second_over_first": y / x if x else None,
        "correction_cosine": (z * z - x * x - y * y) / (2 * x * y) if x and y else None,
        "larger_second_steps": (growing + 1).tolist(),
        "larger_second_max_m": float(second[growing].max()) if len(growing) else None,
    }


def measure(first, second, sign, output):
    base, clock, _ = references()
    sources = [HISTORY[sign]]
    for level, parent in enumerate((first, second), 1):
        d = parent / sign
        meta, steps, _, maximum = read(d, sign, base, clock, level)
        audit_record(d, sign, meta, steps, maximum)
        sources.append(meta["files"]["kinematics.npz"])
    full_clock = np.column_stack([clock, np.full(len(clock), WIDTH)])
    free = np.isnan(surface(sign).constraint)
    data = []
    for parent, digest in zip((P8, first, second), sources, strict=True):
        record = arrays(parent / sign / "kinematics.npz", digest)
        np.testing.assert_array_equal(record["clock"], full_clock)
        u = record["u"]
        require(u.shape == (4156, 750) and np.isfinite(u).all(), "invalid kinematics")
        if not data:
            fixed = u[:, ~free]
        else:
            np.testing.assert_array_equal(u[:, ~free], fixed)
        data.append(u[:, free])
    a, b, c = data
    paths = dict(
        first=norm(b - a, axis=1), second=norm(c - b, axis=1), total=norm(c - a, axis=1)
    )
    report = summarize(**paths)
    with output.open("xb") as f:
        np.savez_compressed(f, clock=clock, **paths)
    return {
        "sign": sign,
        "kinematics_sha256": sources,
        "distances_sha256": sha(output),
        **report,
        "continuum_certified": False,
        "full_history_relative_upper": None,
    }


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("assertions required")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("first", type=Path)
    parser.add_argument("second", type=Path)
    parser.add_argument("sign", choices=TILES)
    args = parser.parse_args()
    target = args.second / args.sign / "hierarchy"
    record = measure(args.first, args.second, args.sign, target.with_suffix(".npz"))
    with target.with_suffix(".json").open("x", newline="\n") as f:
        print(json.dumps(record, indent=2, allow_nan=False), file=f)
