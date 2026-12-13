"""Apply the unchanged private reload driver to the other prescribed boundary path."""

import argparse
from pathlib import Path

from reload import check_case, verify_reload
from uniform import (
    HERE,
    LEVELS,
    level_dir,
    path_case,
    read,
    require,
    run_case,
    save,
    sha,
)


def alternate(n):
    original = path_case("original", n, refine_local=True)
    other = path_case("alternate", n, refine_local=True)
    require(
        [s["target_factor"] for s in original["stages"]]
        == [0.04, 1.0, 0.0, -0.1, 0.1, 0.0],
        "unexpected initial path",
    )
    for i, value in [(3, -0.075), (4, 0.06)]:
        original["stages"][i]["target_factor"] = value
    require(original == other, "additional differences in the second path")
    return other


def frozen(base, work):
    check_case()
    build = verify_reload(base, work)
    results = read(HERE / "reload.json")
    require(
        build["driver_sha256"] == results["driver_sha256"]
        and build["compiled"]["src/stages.rs"] == results["stage_sha256"],
        "use the same reload executable",
    )
    return build


def execute(base, work, n):
    frozen(base, work)
    case = alternate(n)
    control = level_dir(base, "alternate", n, True) / "input.json"
    require(
        read(control) == case
        and sha(control)
        == read(HERE / "current.json")["routes"]["alternate"]["levels"][str(n)][
            "input_sha256"
        ],
        "changed route",
    )
    folder = level_dir(work, "alternate", n, True)
    run_case(work, folder, case)
    frozen(base, work)
    print(n, read(folder / "result.json")["complete"], flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("base", type=Path)
    parser.add_argument("work", type=Path)
    group = parser.add_mutually_exclusive_group(required=True)
    group.add_argument("--level", type=int, choices=LEVELS)
    group.add_argument("--audit", type=Path)
    args = parser.parse_args()
    base, work = args.base.resolve(), args.work.resolve()
    if args.level:
        execute(base, work, args.level)
    else:
        from reload_pair_audit import audit

        save(args.audit, audit(base, work))
