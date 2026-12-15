"""C-01 contact integration refinements on the original 0.75 opening path."""

import argparse
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "2026-12-13-c01-substeps"))
from closed_audit_pair import decision
from closed_loading import BASE_SHA, LEVELS, ORIGINAL, read, require, save, sha
from native_opening import setup
from opening_gate import evaluate, history
from recontact_bridge import configuration as sliding_control
from sliding_cap import record
from weighted_native import GROUND, MESH, run_native

# Per-stage floors at N=256, scaled proportionally at every finer level.
# The unloading and subsequent loading stages share the same contact history.
FLOORS = {
    "balanced": (12, 18, 12, 12),
    "post-open": (8, 18, 12, 12),
    "graded": (10, 15, 10, 10),
    "graded16": (10, 16, 10, 10),
    "graded17": (10, 17, 10, 10),
    "graded18": (10, 18, 10, 10),
    "graded20": (10, 20, 10, 10),
}
MODES = ("opening", "boundary", *FLOORS)
ARCHIVE = "5355c4353e7e0e17c3e266e599a20c139992aa2c9dd9746d34946c54c73abe84"
MESH_SHA = "76c1586e1529c116a5f09e15171772490d34ff918d76ef7b4f31fdd878d3a8c3"
GROUND_SHA = "bb3ffbba96527fb0edbb9a21dc6951fb779866ec08ceeb19889d9c333e47abef"


def configuration(n, mode):
    require(n in LEVELS and mode in MODES, "unknown path")
    require(
        sha(MESH) == MESH_SHA and sha(GROUND) == GROUND_SHA, "different field inputs"
    )
    # Keep the previously passing sliding control during shear and reload.
    if mode in FLOORS:
        data = sliding_control(n, "lower")
        rules = data["settings"]["boundary_refinements"]
        for stage, floor in zip(
            ("open", "recontact", "reverse", "return"), FLOORS[mode], strict=True
        ):
            if stage == "open" and floor == 8:
                continue
            rules.setdefault(stage, {})["minimum_contact_substeps"] = floor * n // 256
        return data
    data = setup(n)[0]
    base = data["joint_system"]["global_step_control"]["path_error"]
    rules = data["settings"]["boundary_refinements"]
    for stage in data["stages"]:
        name = stage["name"]
        key = "minimum_contact_substeps"
        if name == "open" or mode == "boundary":
            rule = rules.setdefault(name, {})
            rule[key] = 2 * rule.get(key, base[key])
    return data


def solve(folder, driver, n, mode):
    require(sha(driver) == ARCHIVE, "use archived C-01 solver")
    inputs = configuration(n, mode)
    digest = run_native(driver, folder, inputs)
    require(digest == ARCHIVE, "driver mismatch")
    save(folder / "receipt.json", record(folder, n, inputs, {"driver_sha256": digest}))


def assess(root, mode):
    require(sha(ORIGINAL) == BASE_SHA, "changed control")
    rows, histories = {}, []
    for n in LEVELS:
        folder = root / mode / str(n)
        config = configuration(n, mode)
        stamp = record(folder, n, config, {"driver_sha256": ARCHIVE})
        require(stamp == read(folder / "receipt.json"), "changed output")
        row, h = history(folder, config, stamp["dissipation.jsonl"])
        rows[str(n)] = dict(**row, receipt=stamp, fields=h.meta)
        histories.append(h)
    trial = evaluate(rows, histories)
    verdict = decision(read(ORIGINAL), trial)
    return {
        "mode": mode,
        "mesh": sha(MESH),
        "ground": sha(GROUND),
        "verdict": verdict,
        "trial": trial,
    }


def summarize(path):
    report = read(path)
    trial, verdict = report["trial"], report["verdict"]
    require(
        sha(ORIGINAL) == BASE_SHA and decision(read(ORIGINAL), trial) == verdict,
        "gate changed",
    )
    return {
        "source_sha256": sha(path),
        "common": trial["meets_on_prefix"],
        "by_stage": trial["verdict"]["passed"],
        "exceptions": trial["verdict"]["exceptions"],
        "peak_attempts": max(
            s["attempts"] for v in trial["levels"].values() for s in v["stages"]
        ),
        "candidate": verdict["candidate"],
        "smaller": verdict["smaller"],
        "gaps": {
            metric: {
                scope: [values["coarse"]["change"], values["fine"]["change"]]
                for scope, values in windows.items()
            }
            for metric, windows in verdict["comparison"].items()
        },
        "stamps": {n: level["receipt"] for n, level in trial["levels"].items()},
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("root", type=Path)
    parser.add_argument("mode", choices=MODES)
    parser.add_argument("--solve", type=int, choices=LEVELS)
    parser.add_argument("--driver", type=Path)
    args = parser.parse_args()
    if args.solve:
        solve(
            args.root / args.mode / str(args.solve), args.driver, args.solve, args.mode
        )
    else:
        report = assess(args.root, args.mode)
        source = args.root / (args.mode + ".json")
        save(source, report)
        if report["verdict"]["comparison"] is not None:
            save(args.root / ("c01-" + args.mode + ".json"), summarize(source))
        print(report["verdict"])
