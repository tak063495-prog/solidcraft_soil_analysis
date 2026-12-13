"""Isolate opening refinement while keeping the weighted recontact settings fixed."""

import argparse
from pathlib import Path

from native_opening import LEVELS, read, require, run_native, save, setup, sha


def inputs(n):
    case, original = setup(n)
    path = case["joint_system"]["global_step_control"]["path_error"]
    rules = case["settings"]["boundary_refinements"]
    require(
        n in LEVELS
        and path["minimum_contact_substeps"] == n // 32
        and rules["open"] == {"minimum_increment": 1 / (262144 * n)}
        and rules["recontact"]
        == {"minimum_contact_substeps": 3 * n // 64, "weight_closed_slip": True},
        "unexpected baseline",
    )
    rules["open"]["minimum_contact_substeps"] = rules["recontact"][
        "minimum_contact_substeps"
    ]
    return case, original["driver_sha256"]


def stamp(folder, n):
    expected, digest = inputs(n)
    require(read(folder / "input.json") == expected, "changed input")
    return {
        "level": n,
        "driver_sha256": digest,
        **{
            name: sha(folder / name)
            for name in (
                "input.json",
                "options.json",
                "result.json",
                "fields/manifest.json",
                "dissipation.jsonl",
            )
        },
    }


def run(root, driver):
    driver = driver.resolve(strict=True)
    require(not root.exists(), "use a fresh folder")
    for n in LEVELS:
        if (root / "stop").exists():
            break
        case, digest = inputs(n)
        require(sha(driver) == digest, "unexpected solver")
        path = root / str(n)
        require(run_native(driver, path, case) == digest, "changed solver")
        save(path / "receipt.json", stamp(path, n))
        print(n, read(path / "result.json")["complete"], flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("root", type=Path)
    parser.add_argument("driver", type=Path)
    args = parser.parse_args()
    run(args.root, args.driver)
