"""Compare all stored production rules to twelve finite C-02 references."""

import argparse
import sys
from pathlib import Path

import numpy as np
from pressure_report import HERE, NATIVE, SECOND, history, load, write

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "tools"))
import compare_wet_joint_quadrature as q

ORDERS = HERE.with_name("2026-12-13-contact-orders")
ORIENTATION = HERE.with_name("2026-12-13-contact-orientation")
ROTATED = (10, 11, 12, 16)
RULES = ("duffy", "rotate-1", "rotate-2", "symmetric")
DEPTHS = (4, 5, 6)
PATH = HERE / "rule-matrix.json"
METRICS = ("slip", "own_active_signed_integral")


def references(clock, orig):
    refs = {}
    hashes = {}
    for side, source in orig.items():
        key = "2660/" + side
        refs[key] = source
        hashes[key] = q.SHIFT_SHA[side]
        for size, folder in ((10640, SECOND.parent), (42560, SECOND)):
            key = f"{size}/{side}"
            meta = load(folder / side / "audit.json")
            q.require(
                meta["sign"] == side and meta["observations"] == 448, "wrong reference"
            )
            hashes[key] = meta["files"]["principal.npz"]
            refs[key] = q.arrays(folder / side / "principal.npz", hashes[key])
        for depth in DEPTHS:
            folder = HERE / f"duffy-{depth}"
            path = folder / side
            record = load(path / "record.json")
            rule = record["shear_quadrature"]
            counts = 72 * 4**depth
            q.require(
                rule["type"] == "duffy6"
                and rule["depth"] == depth
                and rule["points"] == counts,
                "different quadrature",
            )
            level, fields = history(path, side, 9, clock, rule=rule)
            stored = load(folder / "comparison.json")["sides"][side]
            q.require(level == {k: stored[k] for k in level}, "unverified reference")
            key = f"d{depth}/{side}"
            hashes[key] = level["audit"]["principal"]
            refs[key] = fields
    return hashes, refs


def assess(fields, reference):
    values = q.compare(fields, reference)
    return [values[k]["relative"] for k in METRICS]


def gate(rows):
    a = np.asarray(rows)
    q.require(
        a.shape == (12, 2) and np.isfinite(a).all() and a.min() >= 0,
        "incomplete matrix",
    )
    return {
        "max": a.max(axis=0).tolist(),
        "worst": a.argmax(axis=0).tolist(),
        "all_within": bool((a <= q.LIMIT).all()),
        "values": rows,
    }


def verify_prior(order, rule, meta, values, hashes):
    if order <= 16 and rule == "duffy":
        prior = load(ORDERS / f"q{order}" / "summary.json")
        q.require(
            meta["principal_sha256"] == prior["principal_sha256"], "different baseline"
        )
        for label, size in (
            ("comparisons", 2660),
            ("refined_comparisons", 10640),
        ):
            for side in q.SHIFT_SHA:
                item = prior[label][side]
                q.require(
                    values[f"{size}/{side}"] == [item[k]["relative"] for k in METRICS],
                    "historical comparison changed",
                )
    if order in ROTATED:
        record = load(ORIENTATION / f"q{order}" / "comparison.json")
        old = record["rules"][rule]
        for d in record["reference_sha256"]:
            q.require(
                set(d.values()).issubset(hashes.values()), "wrong older reference"
            )
        q.require(
            record["threshold"] == q.LIMIT and meta["active_points"] == old["points"],
            "changed setup",
        )
        for key, row in old["comparison"].items():
            q.require(
                values[key] == [row["slip"], row["integral"]]
                and row["both_within"] == (max(values[key]) <= q.LIMIT),
                "different older comparison",
            )
    if order in q.ORDERS and rule == "duffy":
        for depth in DEPTHS:
            report = load(HERE / f"duffy-{depth}" / "comparison.json")
            old = next(row for row in report["levels"] if row["order"] == order)
            q.require(
                meta["principal_sha256"] == old["principal_sha256"],
                "different native solve",
            )
            for side, item in old["cases"].items():
                q.require(
                    values[f"d{depth}/{side}"]
                    == [item[k]["relative"] for k in METRICS],
                    "changed pressure report",
                )


def report():
    base, clock, orig = q.references()
    hashes, refs = references(clock, orig)
    columns = [
        f"{key}/{side}"
        for key in ("2660", "10640", "42560", "d4", "d5", "d6")
        for side in q.SHIFT_SHA
    ]
    direct = {key: assess(orig[key.split("/")[1]], refs[key]) for key in columns[6:]}
    levels = []
    for order in q.SINGLE_ORDERS:
        for rule in RULES if order in ROTATED else ("duffy",):
            folder = ORDERS if order <= 16 else NATIVE
            if rule != "duffy":
                folder = ORIENTATION / f"q{order}" / rule
            meta, fields = q.read_level(folder, order, clock, base, rule=rule)
            material = load(folder / f"q{order}" / "material.json")
            q.check_material(material, meta)
            values = {key: assess(fields, refs[key]) for key in columns}
            verify_prior(order, rule, meta, values, hashes)
            levels.append(
                {
                    "order": order,
                    "rule": rule,
                    "points": meta["active_points"],
                    "partitions": material["active_point_partitions"],
                    "principal": meta["principal_sha256"],
                    **gate(list(values.values())),
                }
            )
    return {
        "references": columns,
        "principal": hashes,
        "p8_against_deeper": direct,
        "threshold": q.LIMIT,
        "continuous_equilibrium_verified": False,
        "levels": levels,
    }


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--check", action="store_true")
    args = cli.parse_args()
    result = report()
    write(result, PATH, args.check)
    for row in result["levels"]:
        print(
            row["order"],
            row["rule"],
            row["points"],
            *[round(k * 100, 6) for k in row["max"]],
            row["all_within"],
        )
