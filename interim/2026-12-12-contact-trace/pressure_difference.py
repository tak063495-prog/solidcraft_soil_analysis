"""Separate changes from normal subdivision and the standing pad on closed faces."""

import argparse
from pathlib import Path

import numpy as np
from normal_load import ROOT, ROUND_M, SHAPE_NORM
from normal_paths import KN, sources
from pressure_audit import geometry, trace
from pressure_report import (
    HASHES,
    HERE,
    SECOND,
    TOL,
    arrays,
    blocks,
    load,
    peak,
    report,
    write,
)


def history(folder, side, depth):
    actual = folder / side
    archived = HERE / f"balance-{depth}" / side
    record = load(archived / "record.json")
    if load(actual / "record.json") != record:
        raise ValueError("unverified solver inputs")
    src = load(SECOND / side / "audit.json")
    displacements = np.vstack([a["u"] for _, a in blocks(actual, side, src)])
    audit = load(archived / "audit.json")
    obs = arrays(archived / "principal.npz", audit["principal"])
    checks = arrays(archived / "replay.npz", audit["replay"])["checks"]
    return displacements, obs, checks


def compare_side(g, side, first, second):
    from compare_wet_joint_quadrature import compare

    clock, _, _, ids, other, indices, _, _ = sources(g, side)
    a, old, _ = history(first, side, 8)
    b, new, checks = history(second, side, 9)
    delta = a - b
    np.testing.assert_array_equal(delta[:, ~np.isnan(g.constraint)], 0)
    jumps = trace(b, ids, other)
    coeff = -(jumps[:, indices, 2] @ ROOT.T)
    closed = coeff.min(axis=(1, 2)) > ROUND_M
    opened = coeff.max(axis=(1, 2)) < -ROUND_M
    unresolved = checks[:, 2] >= TOL
    # On a strictly positive patch integrate_load returns the full
    # polynomial integral plus a constant floating-point allowance.
    t = np.where(clock[:, 0] == 0, clock[:, 1], 1.0)[:, None]
    scale = np.maximum(1.0, np.linalg.norm((1 - t) * g.initial + t * g.load, axis=1))
    pad = np.sqrt(2) * ROUND_M * KN * SHAPE_NORM / scale
    np.testing.assert_allclose(
        checks[closed, 2] - checks[closed, 1], pad[closed], rtol=1e-13, atol=0
    )
    np.testing.assert_array_equal(
        checks[closed | opened, 0], checks[closed | opened, 1]
    )
    ids_all = np.arange(len(clock))
    return {
        "displacement_l2_pm": peak(np.linalg.norm(delta, axis=1) * 1e12, ids_all),
        "jump_l2_pm": peak(
            np.linalg.norm(trace(delta, ids, other), axis=(1, 2)) * 1e12, ids_all
        ),
        "change_8_relative_to_9": compare(old, new),
        "changed_probe_states": int(np.sum(old["status"] != new["status"])),
        "by_polynomial_sign": {
            name: {
                "steps": int(mask.sum()),
                "unconfirmed": int((mask & unresolved).sum()),
                "deeper_over": int((mask & (checks[:, 1] >= TOL)).sum()),
            }
            for name, mask in [
                ("closed", closed),
                ("open", opened),
                ("mixed", ~(closed | opened)),
            ]
        },
    }


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    for key in ("first", "second", "output"):
        cli.add_argument(key, type=Path)
    cli.add_argument("--check", action="store_true")
    args = cli.parse_args()
    if not __debug__:
        raise ValueError("assertions required")
    for depth in (8, 9):
        folder = HERE / f"balance-{depth}"
        if load(folder / "comparison.json") != report(folder, depth):
            raise ValueError("changed audit")
    g = geometry()
    results = {s: compare_side(g, s, args.first, args.second) for s in HASHES}
    write({"pad_m": ROUND_M, "sides": results}, args.output, args.check)
    for side, row in results.items():
        print(
            side,
            row["displacement_l2_pm"],
            row["jump_l2_pm"],
            row["by_polynomial_sign"],
            row["changed_probe_states"],
        )
