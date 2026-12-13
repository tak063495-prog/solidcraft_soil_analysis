"""Summarize tangential force imbalance at unchanged depth-nine displacements."""

import argparse
from pathlib import Path

import numpy as np
from normal_paths import sources
from pressure_difference import history
from pressure_report import HASHES, NAMES, TOL, digest, load, peak, write
from tangent_path import SIZES, SOLVER, STEPS, baseline, fields, tangential
from traction_history import ratio
from traction_replay import balance_inputs, geometry


def segment(r, indices):
    return {
        "peak": peak(r, indices),
        "over": int(np.count_nonzero(r[indices] >= TOL)),
        "steps": len(indices),
    }


def change(left, right, scale):
    f, signed, square = left
    g, target, reference = right
    delta = np.sqrt(2) * np.linalg.norm(f - g, axis=(1, 2)) / scale
    return {
        "force": ratio(f, g),
        "peak_force_difference_normalized": peak(delta, np.arange(len(scale))),
        "signed_integral": ratio(signed, target),
        # A comparison of norms, not the norm of a spatial difference.
        "instantaneous_slip_norms": ratio(np.sqrt(square), np.sqrt(reference)),
    }


def review(g, solved, replay, side):
    clock, _, _, ids, other, *_ = sources(g, side)
    u, _, _ = history(solved, side, 9)
    before, _, scale = balance_inputs(g, clock, u, ids, other)
    rows = {}
    data = {}
    series = {}
    reference = load(replay / side / "active" / "audit.json")
    for rule, n in SIZES.items():
        folder = replay / side / rule
        audit = load(folder / "audit.json")
        out = folder / "out.bin"
        force, signed, square, counts = fields(out, n)
        r = tangential(force, before, scale)
        if (
            audit
            != {
                "side": side,
                "rule": rule,
                "points": n,
                "increments": STEPS,
                "record": digest(solved / side / "record.json"),
                "jumps": digest(folder / "jumps.bin"),
                "grid": digest(folder / "grid.bin"),
                "source": digest(SOLVER),
                "program": reference["program"],
                "output": digest(out),
                "max_tangent_ratio": float(r.max()),
                "max_step": int(r.argmax()) + 1,
                "over": int(np.sum(r >= TOL)),
            }
            or audit["jumps"] != reference["jumps"]
        ):
            raise ValueError(f"mismatched replay for {side}/{rule}")
        if rule == "active":
            baseline(solved, side, signed, counts, r)
        if (np.sum(signed**2, axis=1) > square + 1e-17).any():
            raise ValueError("slip mean exceeds root mean square")
        data[rule] = (force, signed, square)
        series[side + "_" + rule] = r
        rows[rule] = {
            "audit": audit,
            "partitions": int(counts[:, 3].sum()),
            "stages": {
                name: segment(r, np.flatnonzero(clock[:, 0] == i))
                for i, name in enumerate(NAMES)
            },
        }
    pairs = [(a, b) for a, b in zip(list(SIZES)[:-1], list(SIZES)[1:], strict=True)]
    pairs.extend(("active", b) for b in ("d4", "d5", "d6"))
    return {
        "rules": rows,
        "changes": {f"{a}_vs_{b}": change(data[a], data[b], scale) for a, b in pairs},
    }, series


def report(solved, replay, path, check):
    g = geometry()
    series = {}
    sides = {}
    for side in HASHES:
        sides[side], values = review(g, solved, replay, side)
        series.update(values)
        print(side, sides[side]["changes"]["d5_vs_d6"])
    dst = path.with_suffix(".npz")
    if check:
        with np.load(dst, allow_pickle=False) as stored:
            if set(stored) != set(series):
                raise ValueError("unexpected series")
            for key, values in series.items():
                np.testing.assert_array_equal(stored[key], values)
    else:
        with dst.open("xb") as file:
            np.savez_compressed(file, **series)
    write(
        {
            "threshold": TOL,
            "series_sha256": digest(dst),
            "sides": sides,
            "full_history_relative_upper": None,
        },
        path,
        check,
    )


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    for key in ("solved", "replay", "output"):
        cli.add_argument(key, type=Path)
    cli.add_argument("--check", action="store_true")
    args = cli.parse_args()
    if not __debug__ or args.output.suffix != ".json":
        raise ValueError("need assertions and a JSON destination")
    report(args.solved, args.replay, args.output, args.check)
