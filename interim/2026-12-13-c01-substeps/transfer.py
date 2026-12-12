"""Hold the closing proposal fixed and change only the opening excursion."""

import argparse
from pathlib import Path

from assess import audit_case, score
from balance import LIMITS
from current_root import REVISION, inventory
from roots_audit import audit_trace, check_patch
from uniform import (
    CAP,
    GROUND,
    HERE,
    LEVELS,
    MESH,
    PIECES,
    binary,
    original,
    path_case,
    read,
    require,
    run_case,
    save,
    sha,
)


def transfer_case(n):
    case = path_case("original", n, refine_local=True)
    stage = case["stages"][1]
    require(
        stage["kind"] == "boundary"
        and stage["name"] == "open"
        and stage["target_factor"] == 1
        and case["stages"][2]["target_factor"] == 0,
        "unexpected source path",
    )
    stage["target_factor"] = 0.8
    return case


def verify(work):
    build = read(work / "build.json")
    require(
        build["revision"] == REVISION
        and build["proposal"] == "same_side_closing"
        and build["previous_sha256"] == sha(HERE / "root.json"),
        "unknown closing experiment",
    )
    check_patch(work / "controls", work)
    require(
        inventory(work) == build["compiled"]
        and sha(binary(work)) == build["driver_sha256"],
        "build changed",
    )
    require(build["cap"] == CAP and build["pieces"] == PIECES, "wrong controls")
    return build


def folder(work, n):
    return work / f"reduced-open-{n}"


def measure(work):
    build = verify(work)
    levels = {}
    histories = []
    for n in LEVELS:
        job = folder(work, n)
        summary, history = audit_case(job, n, transfer_case(n), original("original", n))
        summary["closing_audit"] = audit_trace(job, summary["trace_sha256"])
        levels[str(n)] = summary
        histories.append(history)
    return {
        "build_sha256": sha(work / "build.json"),
        "driver_sha256": build["driver_sha256"],
        "mesh_sha256": sha(MESH),
        "ground_sha256": sha(GROUND),
        "independent_limits": LIMITS,
        "opening_factor": 0.8,
        "local_floor_by_level": {str(n): n // 32 for n in LEVELS},
        "levels": levels,
        **score(histories),
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("work", type=Path)
    parser.add_argument("--level", type=int, choices=LEVELS)
    args = parser.parse_args()
    base = args.work.resolve()
    if args.level:
        verify(base)
        target = folder(base, args.level)
        run_case(base, target, transfer_case(args.level))
        print(args.level, read(target / "result.json")["complete"], flush=True)
    else:
        result = measure(base)
        save(base / "transfer.json", result)
        print(result["meets_on_prefix"], result["finite_three_level_gate"], flush=True)
