"""Isolate the initial shear subdivision floor on C-01's lower recontact path."""

import argparse
from pathlib import Path

from bridge_residual import PIN
from closed_loading import LEVELS, input_hash, read, require, sha
from recontact_bridge import configuration as lower
from recontact_bridge_audit import OUT as SOURCE
from recontact_bridge_audit import validate
from sliding_cap import run_path, solver

FLOORS = {"default": 8, "balanced": 12}


def reference():
    require(sha(SOURCE) == PIN, "different recontact reference")
    report = read(SOURCE)
    validate(report)
    return report["cases"]["lower"]["trial"], report["build"]


def configuration(n, mode):
    require(n in LEVELS and mode in FLOORS, "unplanned shear floor")
    data = lower(n, "lower")
    source = read(SOURCE)["cases"]["lower"]["trial"]["levels"][str(n)]
    rules = data["settings"]["boundary_refinements"]
    base = data["joint_system"]["global_step_control"]["path_error"]
    target = FLOORS[mode] * n // 256
    require(
        input_hash(data) == source["receipt"]["input.json"]
        and base["minimum_contact_substeps"] == n // 32
        and rules["recontact"]["minimum_contact_substeps"] == 3 * n // 64
        and rules["shear"]
        == {"cap_sliding_increment": True, "minimum_contact_substeps": n // 16},
        "different lower control",
    )
    if target == base["minimum_contact_substeps"]:
        del rules["shear"]["minimum_contact_substeps"]
    else:
        rules["shear"]["minimum_contact_substeps"] = target
    return data


def run(root, driver, mode):
    require(mode in FLOORS, "unknown shear control")
    _, build = reference()
    require(solver(driver) == build, "wrong driver")
    run_path(root, driver, mode, configuration, build)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("root", type=Path)
    parser.add_argument("driver", type=Path)
    parser.add_argument("mode", choices=tuple(FLOORS))
    args = parser.parse_args()
    run(args.root, args.driver.resolve(strict=True), args.mode)
