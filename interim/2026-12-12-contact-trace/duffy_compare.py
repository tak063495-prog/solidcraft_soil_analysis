"""Recheck C-02 probes and signed integrals for the three re-equilibrated histories."""

import argparse
from pathlib import Path

import numpy as np
from pressure_report import HASHES, HERE, digest, expected_rule, history, load, write

FOLDERS = {"active": "balance-9", "d4": "duffy-4", "d5": "duffy-5"}


def side_by_side(side, clock, fixed):
    from compare_wet_joint_quadrature import compare

    data = {}
    values = {}
    for rule, name in FOLDERS.items():
        folder = HERE / name
        grid = expected_rule(side, None if rule == "active" else int(rule[1]))
        result, samples = history(folder / side, side, 9, clock, rule=grid)
        saved = load(folder / "comparison.json")
        expected = saved["sides"][side]
        if (
            saved["depth"] != 9
            or saved["verification_depth"] != 10
            or any(expected[k] != v for k, v in result.items())
        ):
            raise ValueError("mismatched re-equilibrated record")
        trial = fixed["rules"][rule]["audit"]
        if grid is not None and (
            grid["sha256"] != trial["grid"] or grid["points"] != trial["points"]
        ):
            raise ValueError("grid mismatch between frozen and re-equilibrated runs")
        values[rule] = {
            "principal_sha256": result["audit"]["principal"],
            "frozen_tangential_over": trial["over"],
            "frozen_tangential_max": trial["max_tangent_ratio"],
            "balanced_full_max": result["all"]["max_replayed"],
            "balanced_deeper_over": result["all"]["deeper_over"],
            "unconfirmed_with_allowance": result["all"]["unconfirmed_with_allowance"],
        }
        data[rule] = samples

    pairs = {}
    for trial, ref in (("active", "d4"), ("active", "d5"), ("d4", "d5")):
        a, b = data[trial], data[ref]
        pairs[trial + "_vs_" + ref] = {
            **compare(a, b),
            "changed_states": int(np.sum(a["status"] != b["status"])),
        }
    return {"checks": values, "observations": pairs}


def calculate():
    from compare_wet_joint_quadrature import references

    _, clock, _ = references()
    path = HERE / "tangent-path.json"
    fixed = load(path)["sides"]
    return {
        "fixed_report": digest(path),
        "cases": {side: side_by_side(side, clock, fixed[side]) for side in HASHES},
        "full_history_relative_upper": None,
    }


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("output", type=Path)
    cli.add_argument("--check", action="store_true")
    args = cli.parse_args()
    if not __debug__:
        raise ValueError("assertions required")
    data = calculate()
    write(data, args.output, args.check)
    for side, case in data["cases"].items():
        for name, metrics in case["observations"].items():
            print(
                side,
                name,
                metrics["slip"]["relative"],
                metrics["own_active_signed_integral"]["relative"],
                metrics["changed_states"],
            )
