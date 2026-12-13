"""Certify fixed-displacement normal-force differences using exact nodal data."""

import argparse
from collections import Counter
from fractions import Fraction
from pathlib import Path

import numpy as np
from normal_load import ROOT, assemble, integrate_load
from normal_opening import FACES
from normal_paths import KN, sources
from normal_rational import POWERS, error_atto, normal
from pressure_audit import geometry
from pressure_difference import history
from pressure_report import HASHES, HERE, TOL, load, report, write


def check_layout(g, ids, other, ix):
    positions = (np.array(POWERS) / 4) @ FACES
    np.testing.assert_array_equal(positions, g.nodes[ids][ix][:, :, :2])
    np.testing.assert_array_equal(g.nodes[ids], g.nodes[other])
    if not np.all(g.nodes[ids, 2] == 0.5) or KN != 10**6 or TOL != 1e-10:
        raise ValueError("unknown seam, stiffness or limit")


def summarize(rows):
    table = {}
    for name in ("compression", "open", "zero", "partial", "undecided"):
        group = [r for r in rows if r[1] == name]
        supported = [r for r in group if r[3] is not None]
        peak = max(supported, key=lambda r: r[3], default=None)
        table[name] = {
            "steps": len(group),
            "old_unconfirmed": sum(r[4] for r in group),
            "at_depth": dict(sorted(Counter(str(r[2]) for r in group).items())),
            "exact_normal_checks": len(supported),
            "below_with_normal_only": sum(r[5] for r in supported),
            "max_error_both_sides_1e-18_kn": None
            if peak is None
            else {"step": peak[0], "upper": peak[3]},
        }
    return table


def evaluate(g, folder, side):
    clock, _, _, ids, other, ix, _, _ = sources(g, side)
    check_layout(g, ids, other, ix)
    u, _, checks = history(folder, side, 9)
    rows = rational_rows(u, checks, ids, other, ix)
    return {
        "summary": summarize(rows),
        "stages": [
            summarize([r for r, t in zip(rows, clock, strict=True) if t[0] == j])
            for j in range(7)
        ],
        "without_exact_normal": [r[0] for r in rows if r[3] is None],
    }


def rational_rows(u, checks, ids, other, ix, stop=None):
    """Classify each face pair from the original binary nodal data."""
    rows = []
    for step, (z, check) in enumerate(zip(u[:, 2::3], checks, strict=True), 1):
        if stop is not None and (step - 1) % 128 == 0 and stop.exists():
            raise InterruptedError("stop requested")
        upper, lower = z[ids], z[other]
        kind, level, exact = normal(upper, lower, ix)
        error = None
        confirmed = None
        if exact is not None:
            coeff = -((upper - lower)[ix] @ ROOT.T)
            local, _ = integrate_load(coeff, 10)
            error = error_atto(exact, KN * assemble(local, ix))
            # The normalizing force is at least 1 kN. Only the effect of
            # changing the normal traction is bounded here; the reported
            # floating residual and the other terms are held fixed.
            confirmed = Fraction(float(check[1])) + Fraction(error, 10**18) < Fraction(
                1, 10**10
            )
        rows.append((step, kind, level, error, bool(check[2] >= TOL), confirmed))
    return rows


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("solution", type=Path)
    cli.add_argument("output", type=Path)
    cli.add_argument("--check", action="store_true")
    args = cli.parse_args()
    archive = HERE / "balance-9"
    if not __debug__ or report(archive, 9) != load(archive / "comparison.json"):
        raise ValueError("changed audit or assertions disabled")
    model = geometry()
    results = {}
    for key in HASHES:
        results[key] = evaluate(model, args.solution, key)
        print(key, results[key]["summary"], flush=True)
    write(
        {
            "depth": 9,
            "independent_check_depth": 10,
            "sides": results,
            "full_history_upper": None,
        },
        args.output,
        args.check,
    )
