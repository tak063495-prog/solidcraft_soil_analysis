"""Enclose both normal nodal forces at each partially open C-02 step."""

import argparse
import math
import subprocess
from fractions import Fraction
from pathlib import Path

import numpy as np
from normal_load import ROOT, assemble, integrate_load
from normal_paths import KN, sources
from normal_rational import basis, classify, dyadic, error_atto
from pressure_audit import geometry
from pressure_difference import history
from pressure_exact import check_layout
from pressure_report import HASHES, HERE, TOL, load, report, write

UNIT = 2**90
ATTO = 10**18
DEFAULT_DEPTH = 10


def arg(c, depth):
    if not 0 <= depth <= 15 or len(c) != 15 or max(map(abs, c)) > UNIT:
        raise ValueError("invalid depth or compression polynomial")
    return str(depth) + " " + " ".join(map(str, c)) + "\n"


def moments(exe, requests):
    raw = "".join(arg(c, depth) for c, depth in requests)
    out = subprocess.run([exe], input=raw.encode(), capture_output=True, check=True)
    rows = []
    for line in out.stdout.splitlines():
        n, r, *m = map(int, line.split())
        if n < 1 or r < 1 or len(m) != 15:
            raise ValueError("malformed result")
        rows.append((n, r, m))
    if len(rows) != len(requests) or out.stderr:
        raise ValueError("incomplete moment integration")
    return rows


def polynomial(upper, lower, ix):
    numer, den = dyadic(np.r_[upper, lower])
    root, scale = basis()[0]
    c = (numer[25:] - numer[:25])[ix] @ root.T
    if classify(c)[0] != "partial":
        raise ValueError("expected a certified sign change")
    return c * UNIT // (den * scale)


def dual(rows, ix):
    # Transform intervals in the l1 norm of Bernstein moments back to P4.
    # Both sides, two triangle areas of 1/2. Use an integer ceiling for
    # sqrt(2) times the largest row norm of the Bernstein conversion.
    root, scale = basis()[0]
    gram = max(sum(x * x for x in row) for row in root)
    gain = math.isqrt(2 * gram) + 1
    value = np.zeros(25, dtype=object)
    common = 2 * scale * UNIT
    radius = 0
    for (_, error, m), ids in zip(rows, ix, strict=True):
        np.add.at(value, ids, (np.array(m, dtype=object) @ root) * 10**6)
        radius += error * gain * 10**6
    return (value, common), (radius * ATTO + common - 1) // common


def check_one(step, rows, ix, force, load, ratio):
    estimate, radius = dual(rows, ix)
    change = error_atto(estimate, force)
    # Exact norm of the supplied binary load, rounded down to a whole kN.
    v, d = dyadic(load)
    minimum = max(1, math.isqrt(sum(x * x for x in v)) // d)
    upper = Fraction(float(ratio)) + Fraction(change + radius, minimum * ATTO)
    return {
        "step": step,
        "visits": sum(row[0] for row in rows),
        "norm_floor_kn": minimum,
        "center_change_1e-18_kn": change,
        "radius_1e-18_kn": radius,
        "reported_ratio": float(ratio),
        "upper_1e-15": math.ceil(upper * 10**15),
        "below_with_normal_only": upper < Fraction(1, 10**10),
    }


def evaluate(g, solution, side, exe, steps, depth, stop):
    clock, _, _, ids, other, ix, _, _ = sources(g, side)
    check_layout(g, ids, other, ix)
    u, _, checks = history(solution, side, 9)
    if len(steps) != 182:
        raise ValueError("wrong partial steps")
    return enclose(g, clock, u, checks, ids, other, ix, exe, steps, depth, stop)


def enclose(g, clock, u, checks, ids, other, ix, exe, steps, depth, stop):
    """Bound exactly the supplied sign-changing steps of a verified path."""
    results = []
    if (
        not steps
        or not 0 <= depth <= 15
        or len(clock) != len(u)
        or len(clock) != len(checks)
        or steps != sorted(set(steps))
        or steps[0] < 1
        or steps[-1] > len(clock)
    ):
        raise ValueError("wrong partial steps")
    for start in range(0, len(steps), 12):
        if stop.exists():
            raise InterruptedError("stop requested")
        items = []
        for step in steps[start : start + 12]:
            z = u[step - 1, 2::3]
            a, b = z[ids], z[other]
            exact = polynomial(a, b, ix)
            coeff = -((a - b)[ix] @ ROOT.T)
            local, _ = integrate_load(coeff, 10)
            force = KN * assemble(local, ix)
            stage, t, _ = clock[step - 1]
            load = (1 - t) * g.initial + t * g.load if stage == 0 else g.load
            items.append((exact, step, force, load, checks[step - 1, 1]))
        todo = items
        for d in range(depth, 16):
            if not todo:
                break
            if stop.exists():
                raise InterruptedError("stop requested")
            output = moments(exe, [(c, d) for it in todo for c in it[0]])
            again = []
            for j, it in enumerate(todo):
                row = check_one(it[1], output[j * 2 : j * 2 + 2], ix, *it[2:])
                if not row["below_with_normal_only"] and d < 15:
                    again.append(it)
                else:
                    results.append({"depth": d, **row})
            todo = again
    results.sort(key=lambda r: r["step"])
    if [r["step"] for r in results] != steps:
        raise ValueError("missing results")
    return {
        "below_with_normal_only": sum(r["below_with_normal_only"] for r in results),
        "peak": max(results, key=lambda r: r["upper_1e-15"]),
        "visits_final": sum(r["visits"] for r in results),
        "worst_depth": max(r["depth"] for r in results),
        "rows": results,
    }


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    for name in ("solution", "exe", "output"):
        cli.add_argument(name, type=Path)
    cli.add_argument("--check", action="store_true")
    args = cli.parse_args()
    archive = HERE / "balance-9"
    if (
        not __debug__
        or report(archive, 9) != load(archive / "comparison.json")
        or TOL != 1e-10
    ):
        raise ValueError("changed audit or assertions disabled")
    g = geometry()
    data = load(HERE / "pressure-exact.json")
    ans = {}
    for side in HASHES:
        steps = data["sides"][side]["without_exact_normal"]
        ans[side] = evaluate(
            g,
            args.solution,
            side,
            args.exe,
            steps,
            DEFAULT_DEPTH,
            args.exe.parent / "stop",
        )
        print(side, {k: v for k, v in ans[side].items() if k != "rows"}, flush=True)
    write(
        {
            "initial_depth": DEFAULT_DEPTH,
            "max_depth": 15,
            "sides": ans,
            "full_history_upper": None,
        },
        args.output,
        args.check,
    )
