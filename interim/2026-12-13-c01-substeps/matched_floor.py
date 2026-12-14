"""Run predeclared opening experiments with the original native solver."""

import argparse
from pathlib import Path

from native_opening import LEVELS, read, require, run_native, save, setup, sha


def inputs(
    n,
    *,
    opening_slip=False,
    partial_double=False,
    partial_only=None,
    partial_graded=False,
    recontact_75=False,
    recontact_75_mid=False,
):
    require(partial_only in (None, "open", "recontact"), "unknown partial stage")
    require(
        sum(
            (
                opening_slip,
                partial_double,
                partial_only is not None,
                partial_graded,
                recontact_75,
                recontact_75_mid,
            )
        )
        <= 1,
        "mixed experiments",
    )
    partial = partial_double or partial_only is not None or partial_graded
    case, original = setup(n, partial=partial)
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
    if recontact_75_mid:
        rules["recontact"]["minimum_contact_substeps"] = (
            2 * path["minimum_contact_substeps"]
        )
    elif partial or recontact_75:
        if partial_double or partial_only == "open":
            rules["open"]["minimum_contact_substeps"] = (
                2 * path["minimum_contact_substeps"]
            )
        if partial_graded:
            # Use the original recontact floor during opening before doubling it.
            rules["open"]["minimum_contact_substeps"] = rules["recontact"][
                "minimum_contact_substeps"
            ]
        if (
            partial_double
            or partial_only == "recontact"
            or partial_graded
            or recontact_75
        ):
            rules["recontact"]["minimum_contact_substeps"] *= 2
    else:
        key = "weight_closed_slip" if opening_slip else "minimum_contact_substeps"
        rules["open"][key] = rules["recontact"][key]
    return case, original["driver_sha256"]


def stamp(folder, n, **mode):
    expected, digest = inputs(n, **mode)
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


def run(root, driver, **mode):
    driver = driver.resolve(strict=True)
    require(not root.exists(), "use a fresh folder")
    for n in LEVELS:
        if (root / "stop").exists():
            break
        case, digest = inputs(n, **mode)
        require(sha(driver) == digest, "unexpected solver")
        path = root / str(n)
        require(run_native(driver, path, case) == digest, "changed solver")
        save(path / "receipt.json", stamp(path, n, **mode))
        print(n, read(path / "result.json")["complete"], flush=True)


def add_modes(parser):
    group = parser.add_mutually_exclusive_group()
    group.add_argument(
        "--recontact-75-mid",
        action="store_true",
        help="set only recontact to twice the opening floor on the 0.75 path",
    )
    group.add_argument(
        "--recontact-75",
        action="store_true",
        help="double only the recontact floor on the complete 0.75 opening path",
    )
    group.add_argument(
        "--opening-slip",
        action="store_true",
        help="weight slip before separation while retaining the original substep floor",
    )
    group.add_argument(
        "--partial-double",
        action="store_true",
        help="double opening and recontact substep floors on the partial opening path",
    )
    group.add_argument(
        "--partial-graded",
        action="store_true",
        help="use 1.5 times the opening floor and twice the recontact floor on partial opening",
    )
    group.add_argument(
        "--partial-only",
        choices=("open", "recontact"),
        help="double just one substep floor on the partial opening path",
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("root", type=Path)
    parser.add_argument("driver", type=Path)
    add_modes(parser)
    args = parser.parse_args()
    run(**vars(args))
