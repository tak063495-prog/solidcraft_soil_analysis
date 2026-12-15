"""Compare the audited capped path with two closed-loading refinements."""

import argparse
from pathlib import Path

from closed_proposal import (
    ARTIFACTS,
    HERE,
    LEVELS,
    ORIGINAL,
    ROOT,
    build_id,
    configuration,
    input_hash,
    read,
    require,
    save,
    sha,
)
from weighted_native import run_native

CAPPED = HERE / "closed-proposal.json"
BASE_SHA = "3b5333f971912d62407d5523240564587e4ca822c7d6cc91de6ca0326f3779e6"
CAP_SHA = "669921bcdcac08dbe93cb861724fcd921276ee81ab54cf3193d0f19293b45640"
MODES = ("floor", "weighted")
CLOSED = ("shear", "reverse", "reload", "return")


def parent():
    require(
        sha(CAPPED) == CAP_SHA and sha(ORIGINAL) == BASE_SHA, "different comparison"
    )
    return read(CAPPED)


def settings(n, mode):
    require(n in LEVELS and mode in MODES, "invalid trial")
    data = configuration(n, "capped")
    require(
        input_hash(data)
        == parent()["capped"]["levels"][str(n)]["receipt"]["input.json"],
        "unexpected capped configuration",
    )
    rules = data["settings"]["boundary_refinements"]
    require(
        set(rules) == {"open", "recontact", "reload"}
        and rules["reload"] == {"minimum_contact_substeps": n // 16},
        "different reference floors",
    )
    for name in CLOSED:
        rules[name] = {"minimum_contact_substeps": n // 16}
        if mode == "weighted":
            rules[name]["weight_closed_slip"] = True
    return data


def receipt(folder, n, mode):
    expected = settings(n, mode)
    actual = {name: sha(folder / name) for name in ARTIFACTS}
    require(
        actual["input.json"] == input_hash(expected)
        and read(folder / "input.json") == expected
        and read(folder / "options.json")
        == {
            "full_field_grid": 256,
            "dissipation_history": str(folder / "dissipation.jsonl"),
        },
        "different input or options",
    )
    return {"level": n, "driver_sha256": parent()["build"]["driver_sha256"], **actual}


def run(root, driver, mode):
    require(root.resolve().is_relative_to((ROOT / "runs").resolve()), "use runs/")
    build = parent()["build"]
    require(build_id(driver) == build, "different build")
    dest = root / mode
    dest.mkdir(parents=True)
    save(dest / "build.json", build)
    for n in LEVELS:
        if (root / "stop").exists():
            print("stopped before", n, flush=True)
            break
        require(build_id(driver) == build, "solver changed")
        folder = dest / str(n)
        print(mode, n, "start", flush=True)
        digest = run_native(driver, folder, settings(n, mode))
        require(
            build_id(driver) == build and digest == build["driver_sha256"],
            "solver changed",
        )
        save(folder / "receipt.json", receipt(folder, n, mode))
        result = read(folder / "result.json")
        print(
            mode,
            n,
            result["complete"],
            [s["attempts"] for s in result["stages"]],
            flush=True,
        )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("root", type=Path)
    parser.add_argument("driver", type=Path)
    parser.add_argument("mode", choices=MODES)
    args = parser.parse_args()
    run(args.root, args.driver.resolve(strict=True), args.mode)
