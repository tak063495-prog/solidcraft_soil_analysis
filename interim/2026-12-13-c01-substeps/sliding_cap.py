"""Run two predeclared C-01 paths with an opt-in fully sliding proposal cap."""

import argparse
from pathlib import Path

from closed_loading import LEVELS, ORIGINAL, parent, read, require, save, settings, sha
from closed_loading_audit import OUT as PREVIOUS
from closed_loading_audit import validate
from closed_proposal import ARTIFACTS, ROOT, build_id, input_hash
from weighted_native import run_native

MODES = ("uniform", "restored")
PREVIOUS_SHA = "b2f77c11b783707512ba5778d0e510ca6d2a9e6e2c5835fe598e112bd8a4e85c"


def references():
    require(sha(PREVIOUS) == PREVIOUS_SHA, "different floor study")
    prior = read(PREVIOUS)
    validate(prior)
    return read(ORIGINAL), prior["cases"]["floor"]["trial"]


def configuration(n, mode):
    require(n in LEVELS and mode in MODES, "wrong sliding study")
    data = settings(n, "floor")
    require(
        input_hash(data)
        == read(PREVIOUS)["cases"]["floor"]["trial"]["levels"][str(n)]["receipt"][
            "input.json"
        ],
        "different floor",
    )
    rules = data["settings"]["boundary_refinements"]
    rules["shear"]["cap_sliding_increment"] = True
    if mode == "restored":
        del rules["return"], rules["reverse"]
    return data


def receipt(folder, n, mode, build):
    return record(folder, n, configuration(n, mode), build)


def record(folder, n, config, build):
    checks = {k: sha(folder / k) for k in ARTIFACTS}
    require(
        read(folder / "input.json") == config
        and checks["input.json"] == input_hash(config)
        and read(folder / "options.json")
        == {
            "full_field_grid": 256,
            "dissipation_history": str(folder / "dissipation.jsonl"),
        },
        "different sliding input",
    )
    return {"level": n, "driver_sha256": build["driver_sha256"], **checks}


def solver(driver):
    build = build_id(driver)
    old = parent()["build"]
    require(
        build["mesh_sha256"] == old["mesh_sha256"]
        and build["ground_sha256"] == old["ground_sha256"]
        and build["driver_sha256"] != old["driver_sha256"]
        and {
            k for k, v in build["source_sha256"].items() if old["source_sha256"][k] != v
        }
        == {"src/stages.rs", "src/stages_joint_path_error.rs"},
        "unexpected changes to driver",
    )
    return build


def run(root, driver, mode):
    require(mode in MODES, "wrong sliding study")
    references()
    run_path(root, driver, mode, configuration, solver(driver))


def run_path(root, driver, mode, configure, build):
    require(
        (root / mode).resolve().is_relative_to((ROOT / "runs").resolve())
        and (root / mode).resolve().parent == root.resolve(),
        "new directory under runs required",
    )
    dest = root / mode
    dest.mkdir(parents=True)
    save(dest / "build.json", build)
    for n in LEVELS:
        if (root / "stop").exists():
            print("stopped before", n, flush=True)
            return
        require(solver(driver) == build, "build changed before solve")
        folder = dest / str(n)
        print(mode, n, "start", flush=True)
        digest = run_native(driver, folder, configure(n, mode))
        require(
            digest == build["driver_sha256"] and solver(driver) == build,
            "build changed during solve",
        )
        save(folder / "receipt.json", record(folder, n, configure(n, mode), build))
        result = read(folder / "result.json")
        print(
            mode,
            n,
            result["complete"],
            [s["attempts"] for s in result["stages"]],
            flush=True,
        )


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("root", type=Path)
    cli.add_argument("driver", type=Path)
    cli.add_argument("mode", choices=MODES)
    a = cli.parse_args()
    run(a.root, a.driver.resolve(strict=True), a.mode)
