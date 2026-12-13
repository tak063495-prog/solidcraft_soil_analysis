"""Archive and recheck the two pressure-balanced histories against the native rules."""

import argparse
import json
import shutil
from pathlib import Path

import numpy as np
from normal_paths import HERE, SECOND, sources
from opening_history import NAMES
from pressure_audit import HASHES, TOL, arrays, blocks, digest, geometry
from pressure_balance import LABELS, LIMIT, shear_rule
from traction_history import peak, write

NATIVE = HERE.with_name("2026-12-12-contact-order")


def load(path):
    return json.loads(path.read_bytes())


def expected_rule(side, shear_depth):
    if shear_depth is None:
        return None
    ix = sources(geometry(), side)[5]
    return shear_rule(ix, None, None, shear_depth)[2]


def collect(solved, audit, side, depth, folder, check, *, rule=None):
    source = solved / side
    reference = load(SECOND / side / "audit.json")
    if load(source / "record.json").get("depth", 8) != depth:
        raise ValueError("wrong pressure depth")
    items = []
    for _, row in blocks(source, side, reference, rule=rule):
        items.append(row["steps"])
    steps = np.vstack(items)
    verification = load(audit / side / "audit.json")
    if verification["record"] != digest(source / "record.json"):
        raise ValueError("unverified solver blocks")
    # Verify the original bytes above. Bind the portable audit to the
    # LF-serialized copy so Windows and Unix can check the same archive.
    if not check:
        folder.mkdir(parents=True, exist_ok=False)
    write(load(source / "record.json"), folder / "record.json", check)
    verification["record"] = digest(folder / "record.json")
    write(verification, folder / "audit.json", check)
    files = {key: audit / side / key for key in ("principal.npz", "replay.npz")}
    if check:
        for key, path in files.items():
            if digest(path) != digest(folder / key):
                raise ValueError("different archive")
        with np.load(folder / "steps.npz", allow_pickle=False) as stored:
            np.testing.assert_array_equal(steps, stored["steps"])
    else:
        for key, path in files.items():
            shutil.copyfile(path, folder / key)
        np.savez_compressed(folder / "steps.npz", steps=steps)


def segment(checks, steps, indices):
    v = checks[indices]
    q = steps[indices]
    return {
        "accepted": len(q),
        "newton_updates": int(q[:, 3].sum()),
        "already_within": int((q[:, 3] == 0).sum()),
        "max_updates": int(q[:, 3].max()),
        "backtracks": int(q[:, 8].sum()),
        "max_linear": float(q[:, 1].max()),
        "max_yield": float(q[:, 2].max()),
        "max_replayed": peak(checks[:, 0], indices),
        "max_deeper": peak(checks[:, 1], indices),
        "deeper_over": int((v[:, 1] >= TOL).sum()),
        "max_deeper_with_allowance": peak(checks[:, 2], indices),
        "unconfirmed_with_allowance": int((v[:, 2] >= TOL).sum()),
        "peak_pressure_change_kn": peak(checks[:, 3], indices),
        "peak_displacement_nm": peak(checks[:, 4] * 1e9, indices),
    }


def history(folder, side, depth, clock, *, rule=None):
    points = 42560 if rule is None else rule["points"]
    meta = load(folder / "audit.json")
    record = load(folder / "record.json")
    old = load(SECOND / side / "audit.json")
    if (
        meta["side"] != side
        or meta["record"] != digest(folder / "record.json")
        or record.get("depth", 8) != depth
        or record.get("shear_quadrature") != rule
        or record["source"] != old["files"]
        or record["state"] != "complete"
        or record["accepted"] != len(clock)
        or record["side"] != side
        or record["columns"] != list(LABELS)
    ):
        raise ValueError("wrong audit binding")
    result = arrays(folder / "replay.npz", meta["replay"])
    samples = arrays(folder / "principal.npz", meta["principal"])
    metrics = digest(folder / "steps.npz")
    steps = arrays(folder / "steps.npz", metrics)["steps"]
    checks = result["checks"]
    if (
        steps.shape != (4156, 9)
        or checks.shape != (4156, 5)
        or checks.min() < 0
        or checks[:, 0].max() >= TOL
        or np.any(checks[:, 1] > checks[:, 2])
        or steps[:, 0].max() >= TOL
        or steps[:, 1].max() > TOL
        or steps[:, 2].max() > 1e-8
        or steps[:, 3].max() >= LIMIT
        or steps[:, 4].min() < points
        or steps[:, 7].min() < -1e-14
        or not np.all(result["max_abs"] < [1e-13, 1e-8, 1e-13])
    ):
        raise ValueError("failed equilibrium check")
    np.testing.assert_allclose(checks[:, 0], steps[:, 0], rtol=0, atol=2e-12)
    np.testing.assert_array_equal(
        result["counts"].sum(axis=1), points * np.bincount(clock[:, 0].astype(int))
    )
    rows = {
        name: segment(checks, steps, np.flatnonzero(clock[:, 0] == i))
        for i, name in enumerate(NAMES)
    }
    return {
        "audit": meta,
        "steps_sha256": metrics,
        "partitions": int(steps[:, 4].sum()),
        "peak_saved_errors": result["max_abs"].tolist(),
        "all": segment(checks, steps, np.arange(len(steps))),
        "stages": rows,
    }, samples


def report(folder, depth, *, shear_depth=None):
    from compare_wet_joint_quadrature import ORDERS, compare, read_level, references

    base, clock, _ = references()
    sides = {}
    samples = {}
    for side in HASHES:
        rule = expected_rule(side, shear_depth)
        sides[side], samples[side] = history(
            folder / side, side, depth, clock, rule=rule
        )
        old = SECOND / side
        reference = arrays(
            old / "principal.npz", load(old / "audit.json")["files"]["principal.npz"]
        )
        sides[side]["change_from_discrete"] = compare(samples[side], reference)
        sides[side]["passive_state_changes"] = int(
            np.sum(samples[side]["status"] != reference["status"])
        )
    levels = []
    for q in ORDERS:
        meta, fields = read_level(NATIVE, q, clock, base)
        ratios = {s: compare(fields, samples[s]) for s in HASHES}
        levels.append(
            {
                "order": q,
                "principal_sha256": meta["principal_sha256"],
                "cases": ratios,
                "within_both_finite_rules": all(
                    row["both_within"] for row in ratios.values()
                ),
            }
        )
    return {
        "depth": depth,
        "verification_depth": depth + 1,
        "shear_points": 42560 if rule is None else rule["points"],
        **({"shear_depth": shear_depth} if rule is not None else {}),
        "sides": sides,
        "levels": levels,
        "full_history_relative_upper": None,
    }


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("folder", type=Path)
    cli.add_argument("--depth", type=int, choices=(8, 9), required=True)
    cli.add_argument("--shear-depth", type=int, choices=(3, 4, 5, 6))
    cli.add_argument("--sources", type=Path, nargs=2, metavar=("SOLVED", "AUDIT"))
    cli.add_argument("--check", action="store_true")
    args = cli.parse_args()
    if not __debug__ or (not args.sources and not args.check):
        raise ValueError("need assertions and both sources for generation")
    if args.sources:
        if not args.check:
            args.folder.mkdir(parents=True, exist_ok=False)
        for s in HASHES:
            collect(
                *args.sources,
                s,
                args.depth,
                args.folder / s,
                args.check,
                rule=expected_rule(s, args.shear_depth),
            )
    data = report(args.folder, args.depth, shear_depth=args.shear_depth)
    write(data, args.folder / "comparison.json", args.check)
    for s, r in data["sides"].items():
        print(s, r["all"])
    print(
        "finite comparisons",
        [(x["order"], x["within_both_finite_rules"]) for x in data["levels"]],
    )
