"""Run paired C-01 controls using a single executable and the 0.75 middle floor."""

import argparse
import hashlib
import json
from pathlib import Path

from matched_floor import inputs
from uniform import CAP, GROUND, HERE, LEVELS, MESH, ROOT, read, require, save, sha
from weighted_native import run_native

ORIGINAL = HERE / "opening-75.json"
MID = HERE / "recontact-75-mid.json"
EXPECTED_MID = "494b344a1788baac4f8d0932159c88e1d2b7552ed80cbfd5c2e3599f006d6bd8"
MODES = ("control", "capped")
ARTIFACTS = (
    "input.json",
    "options.json",
    "result.json",
    "fields/manifest.json",
    "dissipation.jsonl",
)


def input_hash(config):
    return hashlib.sha256(
        (json.dumps(config, indent=2, allow_nan=False) + "\n").encode()
    ).hexdigest()


def configuration(n, mode):
    require(n in LEVELS and mode in MODES, "unexpected trial")
    require(
        sha(MID) == EXPECTED_MID and read(MID)["reference"] == sha(ORIGINAL),
        "unexpected parent",
    )
    previous = read(MID)["recontact_75_mid"]
    config, driver = inputs(n, recontact_75_mid=True)
    entry = previous["levels"][str(n)]["receipt"]
    require(
        previous["cap"] == CAP
        and entry["driver_sha256"] == driver
        and entry["input.json"] == input_hash(config)
        and config["stages"][1]["target_factor"] == 0.75
        and config["settings"]["boundary_refinements"]["recontact"]
        == {"minimum_contact_substeps": n // 16, "weight_closed_slip": True},
        "unexpected intermediate input",
    )
    if mode == "capped":
        config["settings"]["boundary_refinements"]["recontact"][
            "cap_closed_increment"
        ] = True
    return config


def build_id(driver, *, source_root=None):
    """The archived source option is for offline verification of historical runs."""
    source = ROOT if source_root is None else source_root
    return {
        "driver_sha256": sha(driver),
        "mesh_sha256": sha(MESH),
        "ground_sha256": sha(GROUND),
        "source_sha256": {
            name: sha(source / name)
            for name in (
                "Cargo.lock",
                "Cargo.toml",
                "examples/c01_methods.rs",
                "examples/c01_methods/controls.rs",
                "src/stages.rs",
                "src/stages_joint_path_error.rs",
                "src/joints_global_step.rs",
            )
        },
    }


def receipt(folder, n, mode, driver_hash):
    config = configuration(n, mode)
    record = {
        "level": n,
        "driver_sha256": driver_hash,
        **{name: sha(folder / name) for name in ARTIFACTS},
    }
    require(
        record["input.json"] == input_hash(config)
        and read(folder / "input.json") == config
        and read(folder / "options.json")
        == {
            "full_field_grid": 256,
            "dissipation_history": str(folder / "dissipation.jsonl"),
        },
        "different input or output options",
    )
    if mode == "control":
        old = read(MID)["recontact_75_mid"]["levels"][str(n)]
        require(
            all(
                record[k] == old["receipt"][k] for k in ARTIFACTS if k != "options.json"
            )
            and read(folder / "fields/manifest.json") == old["fields"]
            and all(
                sha(folder / "fields" / (name + ".bin")) == info["sha256"]
                for name, info in old["fields"]["fields"].items()
            ),
            "control did not reproduce the saved intermediate condition",
        )
    return record


def run(root, driver, mode):
    require(root.resolve().is_relative_to((ROOT / "runs").resolve()), "use runs/")
    build = build_id(driver)
    dest = root / mode
    dest.mkdir(parents=True)
    save(dest / "build.json", build)
    for n in LEVELS:
        if (root / "stop").exists():
            print("stopped before", n, flush=True)
            break
        where = dest / str(n)
        require(build == build_id(driver), "changed build")
        print(mode, n, "start", flush=True)
        binary = run_native(driver, where, configuration(n, mode))
        require(
            binary == build["driver_sha256"] and build == build_id(driver),
            "changed inputs or solver",
        )
        report = receipt(where, n, mode, binary)
        save(where / "receipt.json", report)
        print(
            mode,
            n,
            read(where / "result.json")["complete"],
            report["result.json"],
            flush=True,
        )


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("root", type=Path)
    cli.add_argument("driver", type=Path)
    cli.add_argument("mode", choices=MODES)
    args = cli.parse_args()
    run(args.root, args.driver.resolve(strict=True), args.mode)
