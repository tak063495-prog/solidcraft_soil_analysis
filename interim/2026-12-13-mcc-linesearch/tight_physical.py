"""Compare the two local stopping tests at fixed partitions on all 348 free DOFs."""

import argparse
import json
from pathlib import Path

import numpy as np
from assembly_inputs import ORDER, STRESS, TRIALS, load, load_at_predictor, verified
from batch import HERE, require, save
from physical_assembly import elements, trial
from tight_grid import LEVELS, collect

GRID = "cde6ad675d377bd1a60776fb3411ced4ca459a8c59b9f5b0adb623e0cf94e04e"
ASSEMBLY = "0b4d079a3d4c511216ed6dc77bd5bf9bdee55ff43e16de23cdc5dd2f8f5440d2"


def differences(original, current):
    require(
        original.shape == current.shape and original.shape[1] == 42, "different fields"
    )

    def metrics(start, stop):
        before, after = original[:, start:stop], current[:, start:stop]
        same = np.all(before == after, axis=1)
        scale = np.linalg.norm(before, axis=1)
        require((scale > 0).all(), "zero original field")
        relative = np.linalg.norm(before - after, axis=1) / scale
        largest = int(np.argmax(relative))
        return {
            "changed_points": int((~same).sum()),
            "max_relative": float(relative[largest]),
            "point": largest if not same.all() else None,
        }

    return {"stress": metrics(0, 6), "tangent": metrics(6, 42)}


def field(rows):
    require(
        len(rows) == 1296
        and all(r["error"] is None and r["index"] == i for i, r in enumerate(rows)),
        "incomplete tight responses",
    )
    return np.array([row["update"]["state"][STRESS] + row[ORDER] for row in rows])


def evaluate(inputs, archives, small, remaining, prior, folder):
    grid = verified(HERE / "tight-grid.json", GRID)
    old = verified(HERE / "assembly.json", ASSEMBLY)
    rows, report = collect(inputs, archives, prior, folder)
    require(
        grid == report and not any(batch["errors"] for batch in report["batches"]),
        "unverified grid or failed local solve",
    )
    geom, exponents, values, ledger = load(inputs, archives, small, remaining)
    blocks = list(elements(geom))
    output = {
        "grid": GRID,
        "original": ASSEMBLY,
        "levels": list(LEVELS),
        "reference": {"factor": 256, "tolerance": grid["criterion"]},
        "trials": {},
    }
    for i, t in enumerate(TRIALS):
        strict = {f: field(rows[t, f]) for f in LEVELS}
        changes = {str(f): differences(values[f][i], strict[f]) for f in LEVELS}
        # Mode 1 always denotes the recorded P20 predictor for the ledger check.
        fields = {
            1: values[1][i],
            256: strict[256],
            "standard_256": values[256][i],
            **{f"strict_{f}": strict[f] for f in LEVELS if f != 256},
        }
        result = trial(
            blocks,
            exponents[i],
            fields,
            *load_at_predictor(geom, *ledger[t]),
            modes=tuple(k for k in fields if k != 256),
        )
        previous = old["trials"][str(t)]
        require(
            result["modes"]["standard_256"]["relative_force"]
            == previous["reference_relative_force"]
            and result["modes"]["1"]["relative_force"]
            == previous["modes"]["1"]["relative_force"],
            "original assembled residual changed",
        )
        result["same_factor_comparison"] = changes
        for factor in (1, 16, 128):
            standard = previous["modes"][str(factor)]
            row = result["modes"][f"strict_{factor}"]
            row["force_diff_over_standard_diff"] = (
                row["force_diff_kn"] / standard["force_diff_kn"]
            )
            row["tangent_diff_over_standard_diff"] = (
                row["tangent_diff_kn_m"] / standard["tangent_diff_kn_m"]
            )
        output["trials"][str(t)] = result
        print("checked", t, flush=True)
    return output


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for arg in ("inputs", "archives", "small", "remaining", "prior", "folder"):
        parser.add_argument(arg, type=Path)
    parser.add_argument("--save", type=Path)
    args = parser.parse_args()
    report = evaluate(
        args.inputs, args.archives, args.small, args.remaining, args.prior, args.folder
    )
    if args.save:
        save(args.save, report)
    else:
        require(
            report == json.loads((HERE / "tight-physical.json").read_bytes()),
            "changed tight comparison",
        )


if __name__ == "__main__":
    main()
