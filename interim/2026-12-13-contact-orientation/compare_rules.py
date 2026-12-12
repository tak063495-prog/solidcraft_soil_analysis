"""Compare each re-equilibrated rule and separate fixed-path integration effects."""

import argparse
import json
from pathlib import Path

import numpy as np
from retain import DEFAULT, HERE, RULES, driver, require, sha, study
from response import partition


def read(path):
    return json.loads(path.read_bytes())


def validate_fixed(report, paths, q, target):
    require(report["order"] == q and set(paths) == set(RULES), "wrong fixed path")
    require(
        set(report["partitions"]) == set(report["files"]) == set(RULES),
        "incomplete rules",
    )
    for rule, values in paths.items():
        require(
            values.shape == (448, 3) and np.isfinite(values).all(),
            "bad integral series",
        )
        require((values[:, 2] == 0).all(), "normal slip on a flat face")
    require(0 <= report["maximum_traction_difference_kpa"] < 1e-8, "traction mismatch")
    average = np.mean([paths[k] for k in RULES[:3]], axis=0)
    for key, expected in [
        ("maximum_integral_difference_m3", target),
        ("maximum_average_difference_m3", average),
    ]:
        err = np.max(abs(paths["symmetric"] - expected))
        require(err == report[key] and err < 1e-13, "fixed path agreement")
    require(
        sum(report["partitions"][k] for k in RULES[:3])
        == report["partitions"]["symmetric"],
        "different material partitions on the same trajectory",
    )


def finite(result):
    pairs = {}
    for name, size in [
        ("comparisons", 2660),
        ("refined_comparisons", 10640),
        ("second_comparisons", 42560),
    ]:
        for sign, item in result[name].items():
            pairs[f"{size}/{sign}"] = {
                "slip": item["slip"]["relative"],
                "integral": item["own_active_signed_integral"]["relative"],
                "both_within": item["both_within"],
            }
    require(len(pairs) == 6, "missing reference")
    return {
        "points": result["active_points"],
        "comparison": pairs,
        "maximum_slip": max(row["slip"] for row in pairs.values()),
        "maximum_integral": max(row["integral"] for row in pairs.values()),
        "all_six_within": result["all_six_within"],
    }


def difference(symmetric, fixed, actual):
    p = partition(symmetric, fixed, actual)
    # All three terms use the same symmetric norm. The six gate ratios
    # above instead use each separate shifted reference norm.
    d = float(np.linalg.norm(symmetric))
    return {
        "fixed_m3": p["quadrature_m3"],
        "response_m3": p["equilibrium_response_m3"],
        "cross_m6": p["cross_m6"],
        "total_m3": p["total_m3"],
        "symmetric_m3": d,
        "relative_to_symmetric": p["total_m3"] / d if d else None,
    }


def summary(folder, q):
    report = read(folder / "fixed.json")
    paths = study.arrays(folder / "fixed.npz", report["fixed_sha256"])
    base, clock, original = study.references()
    results = {}
    integrals = {}
    for rule in RULES:
        root = DEFAULT if rule == "duffy" else folder / rule
        meta, data = study.read_level(root, q, clock, base, rule=rule)
        material = read(root / f"q{q}" / "material.json")
        study.check_material(material, meta)
        require(report["solver_sha256"] == meta["solver_sha256"], "mixed solvers")
        require(
            report["files"][rule]
            == {
                name: meta[name + "_sha256"]
                for name in ("principal", "steps", "increments", "operators")
            },
            "wrong replay source",
        )
        require(
            report["partitions"][rule] >= 4156 * meta["active_points"], "missing steps"
        )
        if rule == "symmetric":
            require(
                report["partitions"][rule] == material["active_point_partitions"],
                "wrong partition count",
            )
        integrals[rule] = data["signed_area_integral"]
        results[rule] = finite(
            driver.summarize(meta, data, base, original, all_references=True)
        )

    target = integrals["symmetric"]
    validate_fixed(report, paths, q, target)
    for rule in RULES[:3]:
        args = target, paths[rule], integrals[rule]
        results[rule]["difference"] = difference(*args)
        results[rule]["by_stage"] = [
            difference(*(x[i : i + 64] for x in args)) for i in range(0, 448, 64)
        ]
    return {
        "order": q,
        "fixed_report_sha256": sha(folder / "fixed.json"),
        "reference_sha256": [study.SHIFT_SHA, driver.REFINED_SHA, driver.SECOND_SHA],
        "threshold": study.LIMIT,
        "rules": results,
        "full_history_relative_upper": None,
        "continuum_certified": False,
    }


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("assertions required")
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("order", type=int, choices=driver.SINGLE_ORDERS)
    cli.add_argument("--root", type=Path, default=HERE)
    args = cli.parse_args()
    folder = args.root / f"q{args.order}"
    data = summary(folder, args.order)
    with (folder / "comparison.json").open("x", newline="\n") as f:
        print(json.dumps(data, indent=2, allow_nan=False), file=f)
    for rule, result in data["rules"].items():
        print(
            rule,
            f"{result['maximum_slip']:.6%}",
            f"{result['maximum_integral']:.6%}",
            result["all_six_within"],
        )
