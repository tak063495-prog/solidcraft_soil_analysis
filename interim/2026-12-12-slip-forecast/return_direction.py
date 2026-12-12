"""Decompose the return-stage reversal without assigning unobserved event times."""

import argparse
import hashlib
import json
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
P21 = HERE.with_name("2026-11-29-remaining-p21")
P23 = HERE.with_name("2026-11-29-remaining-p23")


def split(increments, arc):
    length = np.linalg.norm(increments, axis=1)
    if (
        increments.shape != (3, 3)
        or arc.shape != (3,)
        or not np.isfinite([*length, *arc]).all()
        or (length <= 0).any()
        or (arc + 1e-18 < length).any()
    ):
        raise ValueError("expected three nonzero chords within measured arc lengths")
    unit = increments / length[:, None]
    excess = arc - length
    mean = (unit[:-1] + unit[1:]) / 2
    terms = dict(
        arc=-np.diff(arc)[:, None] * mean,
        excess=np.diff(excess)[:, None] * mean,
        direction=-np.diff(unit, axis=0) * ((length[:-1] + length[1:]) / 2)[:, None],
    )
    np.testing.assert_allclose(
        sum(terms.values()), -np.diff(increments, axis=0), rtol=1e-13, atol=1e-20
    )
    return unit, excess, terms


def measure():
    path = P21 / "c01/original/return-point-differences.npz"
    prior = json.loads((P23 / "c01/original/first-negative.json").read_text())
    (record,) = (
        r
        for r in prior
        if r["point"] == 10 and r["field"] == "plastic_slip" and r["grid"] == "trial"
    )
    with np.load(path, allow_pickle=False) as data:
        times = data["progress"]
        ix = np.flatnonzero((times >= record["left"]) & (times <= record["right"]))
        assert times[ix].tolist() == [record["left"], record["right"]]
        assert data["common_trial_end"][ix].all()
        status = data["contact_status"][:, ix, 10]
        assert status.tolist() == [[0, 2]] * 3
        values = data["plastic_slip_native_m"][:, ix, 10]
        arc = np.diff(data["accumulated_native_m"][:, ix, 10], axis=1).ravel()
        measured = data["plastic_slip_dot_m2"][ix, 10]
    increments = values[:, 1] - values[:, 0]
    np.testing.assert_array_equal(increments, record["slip_increment_by_level_m"])
    gaps = -np.diff(values, axis=0)
    np.testing.assert_array_equal(gaps[:, 0], record["gap_before_m"])
    np.testing.assert_array_equal(gaps[:, 1], record["gap_after_m"])
    unit, excess, terms = split(increments, arc)
    other = gaps.mean(axis=1)[::-1]
    changes = {k: (v * other).sum(axis=1) for k, v in terms.items()}
    np.testing.assert_allclose(
        sum(changes.values()), record["symmetric_change_m2"], rtol=1e-10, atol=1e-32
    )
    np.testing.assert_allclose(
        sum(changes.values()).sum(), measured[1] - measured[0], rtol=1e-10, atol=1e-32
    )

    def after(parts):
        a, b = gaps[:, 0] + sum(terms[k] for k in parts)
        return float(a @ b)

    checks = {
        name: after(only)
        for name, only in [
            ("arc_only", ["arc"]),
            ("direction_only", ["direction"]),
            ("without_direction", ["arc", "excess"]),
            ("all", list(terms)),
        ]
    }
    np.testing.assert_allclose(checks["all"], measured[1], rtol=1e-10)
    return dict(
        source_sha256=hashlib.sha256(path.read_bytes()).hexdigest(),
        point=10,
        levels=[256, 512, 1024],
        progress=times[ix].tolist(),
        status=status.tolist(),
        net_slip_m=increments.tolist(),
        unit=unit.tolist(),
        arc_m=arc.tolist(),
        arc_minus_chord_m=excess.tolist(),
        direction_difference_norm=np.linalg.norm(
            np.diff(unit, axis=0), axis=1
        ).tolist(),
        endpoints_dot_m2=measured.tolist(),
        symmetric_change_m2={k: v.tolist() for k, v in changes.items()},
        algebraic_endpoint_dot_m2=checks,
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("assertions required")
    cli = argparse.ArgumentParser()
    cli.add_argument("output", type=Path)
    args = cli.parse_args()
    result = measure()
    with args.output.open("x", encoding="utf8", newline="\n") as f:
        print(json.dumps(result, indent=2, allow_nan=False), file=f)
