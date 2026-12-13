"""Run the native benchmark at one of two predeclared opening targets."""

import argparse
import hashlib
import json
from pathlib import Path

from weighted_native import HERE, LEVELS, inputs, read, require, run_native, save, sha

PARTIAL = 0.04 + (0.75 - 0.04) * 12 / 256


def setup(n, *, control=False, partial=False):
    config, _ = inputs(n)
    original = read(HERE / f"weighted-native-{n}.json")
    data = (json.dumps(config, indent=2, allow_nan=False) + "\n").encode()
    require(
        hashlib.sha256(data).hexdigest() == original["input_sha256"],
        "different parent case",
    )
    stage = config["stages"][1]
    require(
        stage["name"] == "open" and stage["target_factor"] == 1,
        "different loading path",
    )
    require(
        config["stages"][0]["name"] == "shear"
        and config["stages"][0]["target_factor"] == 0.04,
        "different opening origin",
    )
    stage["target_factor"] = PARTIAL if partial else 0.75
    if control:
        rules = config["settings"]["boundary_refinements"]["recontact"]
        require(rules.pop("weight_closed_slip") is True, "missing slip weight")
    return config, original


def receipt(folder, n, *, control=False, partial=False):
    config, original = setup(n, control=control, partial=partial)
    require(read(folder / "input.json") == config, "different opening input")
    return {
        "level": n,
        "parent_input_sha256": original["input_sha256"],
        "driver_sha256": original["driver_sha256"],
        **{
            name: sha(folder / name)
            for name in (
                "input.json",
                "options.json",
                "result.json",
                "dissipation.jsonl",
                "fields/manifest.json",
            )
        },
    }


def run(folder, n, driver, *, control=False, partial=False):
    config, original = setup(n, control=control, partial=partial)
    require(sha(driver) == original["driver_sha256"], "different reference binary")
    run_native(driver, folder, config)
    record = receipt(folder, n, control=control, partial=partial)
    save(folder / "receipt.json", record)
    print(
        n, read(folder / "result.json")["complete"], record["result.json"], flush=True
    )


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("root", type=Path)
    cli.add_argument("driver", type=Path)
    cli.add_argument(
        "--partial",
        action="store_true",
        help="stop loading at sample 12 of the 75% opening path",
    )
    cli.add_argument(
        "--control",
        action="store_true",
        help="use the original unweighted recontact rule",
    )
    args = cli.parse_args()
    for n in LEVELS:
        if (args.root / "stop").exists():
            print("Stopped between levels")
            break
        run(
            args.root / str(n),
            n,
            args.driver.resolve(strict=True),
            control=args.control,
            partial=args.partial,
        )
