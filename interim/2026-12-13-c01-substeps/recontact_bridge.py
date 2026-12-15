"""Hold the accepted sliding proposal and revisit only the recontact floor."""

import argparse
from pathlib import Path

from closed_loading import LEVELS, input_hash, read, require, sha
from sliding_cap import configuration as original
from sliding_cap import run_path, solver
from sliding_cap_audit import OUT as SOURCE
from sliding_cap_audit import validate

PIN = "358c21dfe8d342417d66e3d2268f43eeecb15f21d80e574143326180fbe3894c"
FLOORS = {"lower": 12, "middle": 14}


def reference():
    require(sha(SOURCE) == PIN, "different sliding report")
    saved = read(SOURCE)
    validate(saved)
    return saved["cases"]["restored"]["trial"], saved["build"]


def configuration(n, mode):
    require(mode in FLOORS and n in LEVELS, "unplanned floor or level")
    data = original(n, "restored")
    expected = read(SOURCE)["cases"]["restored"]["trial"]["levels"][str(n)]
    rule = data["settings"]["boundary_refinements"]["recontact"]
    require(
        input_hash(data) == expected["receipt"]["input.json"]
        and rule
        == {
            "minimum_contact_substeps": n // 16,
            "weight_closed_slip": True,
            "cap_closed_increment": True,
        },
        "different restored input",
    )
    rule["minimum_contact_substeps"] = FLOORS[mode] * n // 256
    return data


def run(root, driver, mode):
    require(mode in FLOORS, "unknown recontact floor")
    _, build = reference()
    require(solver(driver) == build, "different archived driver")
    run_path(root, driver, mode, configuration, build)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("root", type=Path)
    p.add_argument("driver", type=Path)
    p.add_argument("mode", choices=tuple(FLOORS))
    a = p.parse_args()
    run(a.root, a.driver.resolve(strict=True), a.mode)
