"""Compare the unmodified c01_methods example with the retained slip-weight study."""

import argparse
import json
import subprocess
from pathlib import Path

from fixed_transfer import case
from uniform import (
    CAP,
    GROUND,
    HERE,
    LEVELS,
    MESH,
    ROOT,
    Fields,
    read,
    require,
    save,
    sha,
)

REFERENCE = HERE / "weighted-step.json"
REFERENCE_SHA = "314ced278ca7088fe7931d8fe9016674660e7df6d8122d785e11209be71ca986"


def inputs(n):
    require(sha(REFERENCE) == REFERENCE_SHA, "changed weighted study")
    report = read(REFERENCE)
    build = report["build"]
    require(
        sha(MESH) == build["mesh_sha256"]
        and sha(GROUND) == build["ground_sha256"]
        and build["proposal"] == "slip-weight-4"
        and build["cap"] == CAP,
        "different benchmark",
    )
    config = case("original", n)
    config["settings"]["boundary_refinements"]["recontact"]["weight_closed_slip"] = True
    return config, report["levels"][str(n)]


def verify(folder, n):
    config, reference = inputs(n)
    require(read(folder / "input.json") == config, "different native configuration")
    result = read(folder / "result.json")
    # The study adds two peak ratios from its trace to each stage summary.
    # Compare the original, unannotated output byte for byte using its digest.
    require(
        result["complete"]
        and sha(folder / "result.json") == reference["result_sha256"]
        and sum(s["accepted"] for s in result["stages"]) == reference["accepted"]
        and sum(s["attempts"] for s in result["stages"]) == reference["attempts"]
        and all(s["attempts"] <= CAP for s in result["stages"]),
        "different stage results",
    )
    require(
        sha(folder / "dissipation.jsonl") == reference["dissipation_sha256"],
        "different accepted history",
    )
    expected = reference["fields"]
    require(
        read(folder / "fields/manifest.json") == expected
        and expected["count"] == 1792
        and len(expected["fields"]) == 22,
        "different common fields",
    )
    for name, item in expected["fields"].items():
        require(
            sha(folder / "fields" / (name + ".bin")) == item["sha256"],
            "different field: " + name,
        )
    return {
        "level": n,
        "study_sha256": REFERENCE_SHA,
        "input_sha256": sha(folder / "input.json"),
        "result_sha256": reference["result_sha256"],
        "dissipation_sha256": reference["dissipation_sha256"],
        "attempts": reference["attempts"],
        "accepted": reference["accepted"],
        "samples": expected["count"],
        "fields": len(expected["fields"]),
    }


def run_native(driver, folder, config):
    require(folder.resolve().is_relative_to((ROOT / "runs").resolve()), "use runs/")
    digest = sha(driver)
    folder.mkdir(parents=True)
    save(folder / "input.json", config)
    save(
        folder / "options.json",
        {
            "full_field_grid": 256,
            "dissipation_history": str(folder / "dissipation.jsonl"),
        },
    )
    command = [
        driver,
        MESH,
        GROUND,
        folder / "input.json",
        folder / "result.json",
        "--methods",
        folder / "options.json",
    ]
    with (
        Fields(folder / "fields", 256, "native") as fields,
        subprocess.Popen(command, stdout=subprocess.PIPE) as proc,
    ):
        try:
            for line in proc.stdout:
                fields.native(*json.loads(line))
        except BaseException:
            proc.kill()
            raise
        if proc.wait():
            raise subprocess.CalledProcessError(proc.returncode, command)
    require(sha(driver) == digest, "driver changed during solve")
    return digest


def solve(driver, folder, n):
    config, _ = inputs(n)
    digest = run_native(driver, folder, config)
    save(folder / "verified.json", {"driver_sha256": digest, **verify(folder, n)})


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("folder", type=Path)
    parser.add_argument("level", type=int, choices=LEVELS)
    parser.add_argument("driver", type=Path)
    parser.add_argument("--check", action="store_true")
    args = parser.parse_args()
    if not args.check:
        solve(args.driver.resolve(), args.folder, args.level)
    record = {"driver_sha256": sha(args.driver), **verify(args.folder, args.level)}
    require(read(args.folder / "verified.json") == record, "different execution record")
    print(json.dumps(record, indent=2))
