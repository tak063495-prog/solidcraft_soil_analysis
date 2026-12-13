"""Enclose the continuous normal contribution for a fixed Duffy shear history."""

import argparse
import math
import subprocess
from collections import Counter
from fractions import Fraction
from pathlib import Path
from tempfile import TemporaryDirectory

import numpy as np
from duffy_pair import accepted
from normal_paths import sources
from pressure_exact import check_layout, rational_rows
from pressure_partial import ATTO, DEFAULT_DEPTH, enclose
from pressure_report import (
    HASHES,
    HERE,
    NAMES,
    TOL,
    arrays,
    digest,
    geometry,
    load,
    report,
    write,
)

SOURCE = HERE / "normal_partial.rs"
TARGET = Fraction(1, 10**10)


def summarize(rows, clipped, checks, clock):
    """Reconcile the disjoint certificates. Never round a borderline result down."""
    indexed = {r["step"]: r for r in clipped}
    expected = [r[0] for r in rows if r[1] == "partial"]
    if (
        list(indexed) != expected
        or len(clipped) != len(expected)
        or [r[0] for r in rows] != list(range(1, len(clock) + 1))
    ):
        raise ValueError("incomplete or duplicate force certificates")
    if len(checks) != len(clock) or not np.isfinite(checks).all() or checks.min() < 0:
        raise ValueError("invalid replay")
    values = []
    for (step, kind, depth, err, prior, passed), check in zip(
        rows, checks, strict=True
    ):
        r = Fraction(float(check[1]))
        if prior != bool(check[2] >= TOL) or kind not in (
            "compression",
            "open",
            "zero",
            "partial",
            "undecided",
        ):
            raise ValueError("invalid sign or prior result")
        if kind == "partial":
            item = indexed[step]
            if (
                err is not None
                or item["reported_ratio"] != check[1]
                or not (DEFAULT_DEPTH <= item["depth"] <= 15)
            ):
                raise ValueError("mismatched partial certificate")
            depth = item["depth"]
            err = item["center_change_1e-18_kn"] + item["radius_1e-18_kn"]
            scale = item["norm_floor_kn"]
            if scale < 1 or err < 0:
                raise ValueError("negative certificate or scale")
            upper = r + Fraction(err, scale * ATTO)
            passed = item["below_with_normal_only"]
            if math.ceil(upper * 10**15) != item["upper_1e-15"]:
                raise ValueError("changed partial estimate")
        elif kind == "undecided":
            if err is not None or passed is not None:
                raise ValueError("undetermined sign counted")
            upper = None
        else:
            if err is None or err < 0:
                raise ValueError("invalid exact result")
            upper = r + Fraction(err, ATTO)
        if upper is not None and (upper < TARGET) is not passed:
            raise ValueError("inconsistent decision")
        values.append((step, kind, depth, upper, prior, passed))

    def group(subset):
        peak = max(
            (x for x in subset if x[3] is not None), key=lambda x: x[3], default=None
        )
        return {
            "count": len(subset),
            "kinds": dict(sorted(Counter(x[1] for x in subset).items())),
            "partial_depths": dict(
                sorted(Counter(str(x[2]) for x in subset if x[1] == "partial").items())
            ),
            "prior_unconfirmed": sum(x[4] for x in subset),
            "below_with_normal_only": sum(x[5] is True for x in subset),
            "unconfirmed": [x[0] for x in subset if x[5] is not True],
            "peak_upper_1e-15": None
            if peak is None
            else {"step": peak[0], "value": math.ceil(peak[3] * 10**15)},
        }

    return {
        "all": group(values),
        "stages": {
            name: group([x for x, t in zip(values, clock, strict=True) if t[0] == j])
            for j, name in enumerate(NAMES)
        },
    }


def solve(g, parent, side, depth, audit, exe, stop):
    folder = HERE / f"duffy-{depth}" / side
    clock, _, _, ids, other, ix, *_ = sources(g, side)
    check_layout(g, ids, other, ix)
    if load(parent / side / "record.json") != load(folder / "record.json"):
        raise ValueError("solution differs from the audited history")
    history = accepted(parent, side, ix, depth)
    checks = arrays(folder / "replay.npz", audit["audit"]["replay"])["checks"]
    with np.load(folder / "steps.npz", allow_pickle=False) as file:
        np.testing.assert_array_equal(file["steps"], history["steps"])
    u = history["u"]
    rows = rational_rows(u, checks, ids, other, ix, stop)
    steps = [r[0] for r in rows if r[1] == "partial"]
    result = (
        enclose(g, clock, u, checks, ids, other, ix, exe, steps, DEFAULT_DEPTH, stop)[
            "rows"
        ]
        if steps
        else []
    )
    summary = summarize(rows, result, checks, clock)
    if (
        summary["all"]["prior_unconfirmed"]
        != audit["all"]["unconfirmed_with_allowance"]
    ):
        raise ValueError("old allowance count changed")
    print(side, depth, summary["all"], flush=True)
    return {"audit": audit["audit"], **summary, "partial": result}


def run(parent, work, out, depth, check):
    if not __debug__ or TOL != 1e-10:
        raise ValueError("assertions and original threshold required")
    work.mkdir(parents=True, exist_ok=True)
    stop = work / "stop"
    if stop.exists():
        raise InterruptedError("stopped before build")
    archive = HERE / f"duffy-{depth}"
    info = report(archive, 9, shear_depth=depth)
    if info != load(archive / "comparison.json"):
        raise ValueError("different pressure report")
    # Build from the recorded Rust source with integer overflow checks enabled.
    g = geometry()
    code = digest(SOURCE)
    with TemporaryDirectory(dir=work) as tmp:
        exe = (Path(tmp) / "normal_partial.exe").resolve()
        subprocess.run(
            [
                "rustc",
                "--edition=2021",
                "-O",
                "-C",
                "overflow-checks=yes",
                SOURCE,
                "-o",
                exe,
            ],
            check=True,
        )
        results = {
            s: solve(g, parent, s, depth, info["sides"][s], exe, stop) for s in HASHES
        }
    if code != digest(SOURCE):
        raise ValueError("changed integer integrator")
    if not check:
        out.mkdir(parents=True, exist_ok=True)
    write(
        {
            "shear_depth": depth,
            "shear_points": info["shear_points"],
            "pressure_depth": 9,
            "replay_depth": 10,
            "source": code,
            "comparison": digest(archive / "comparison.json"),
            "sides": results,
            "full_history_relative_upper": None,
        },
        out / f"depth-{depth}.json",
        check,
    )


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    for key in ("parent", "work", "out"):
        cli.add_argument(key, type=Path)
    cli.add_argument("depth", type=int, choices=(4, 5, 6))
    cli.add_argument("--check", action="store_true")
    run(**vars(cli.parse_args()))
