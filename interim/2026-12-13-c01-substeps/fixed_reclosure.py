"""Compare C, D and G against their single common recontact substep floor."""

import argparse
from pathlib import Path

from boundary_options import folder as reduced_folder
from boundary_options import options
from boundary_reaction import CANDIDATE
from closing_refinement import FLOOR, changed, checked_trial, destination, refined
from closing_refinement import folder as fine_folder
from recontact_floor import compare_trial, same_prefix
from reload_pair_audit import stage_verdict
from uniform import HERE, LEVELS, PIECES, read, require, save, sha

CLOSING = HERE / "closing-refinement.json"
FIXED = HERE / "fixed-reclosure.json"
SOURCES = {"C": CANDIDATE, "D": FLOOR, "G": CLOSING}


def controls(n):
    return {"C": options(n, reduced=True), "D": changed(n), "G": refined(n)}


def common_choice():
    layout = {}
    for n in LEVELS:
        layout[n] = {}
        source = options(n, reduced=True)
        base = source["joint_system"]["global_step_control"]["path_error"][
            "minimum_contact_substeps"
        ]
        for name, case in controls(n).items():
            extra = case["settings"]["boundary_refinements"].pop("recontact", {})
            require(
                set(extra) <= {"minimum_contact_substeps"} and case == source,
                "different inputs beyond the recontact floor",
            )
            count = extra.get("minimum_contact_substeps", base)
            require(
                type(count) is int and count >= base and count not in layout[n],
                "invalid recontact choice",
            )
            layout[n][count] = name
    shared = set.intersection(*(set(row) for row in layout.values()))
    require(shared == {PIECES} and PIECES == 32, "expected a unique common floor of 32")
    return {n: row[PIECES] for n, row in layout.items()}


def fixed(n):
    return controls(n)[common_choice()[n]]


def location(work, n):
    key = common_choice()[n]
    if key == "C":
        return reduced_folder(work, n, True)
    return {"D": destination, "G": fine_folder}[key](work, n)


def checked_closing(work):
    prior = checked_trial(work, FLOOR)
    data = read(CLOSING)
    require(
        data["baseline_sha256"] == sha(FLOOR)
        and data["driver_sha256"] == prior["driver_sha256"]
        and data["verdict"] == stage_verdict(data)
        and data["verdict"]["complete"],
        "wrong reclosure study",
    )
    for n in LEVELS:
        f = fine_folder(work, n) / "input.json"
        require(
            read(f) == refined(n) and sha(f) == data["levels"][str(n)]["input_sha256"],
            "wrong G input",
        )
        same_prefix(data["comparisons"][str(n)], "recontact")
    return data


def check_reuse(data):
    require(
        data["reused"] == {str(n): k for n, k in common_choice().items()}
        and data["sources_sha256"] == {k: sha(f) for k, f in SOURCES.items()}
        and data["verdict"] == stage_verdict(data)
        and data["verdict"]["complete"]
        and data["driver_sha256"] == read(CANDIDATE)["control"]["driver_sha256"]
        and data["baseline_sha256"] == sha(FLOOR),
        "invalid common floor comparison",
    )
    for n, key in common_choice().items():
        require(
            data["levels"][str(n)] == read(SOURCES[key])["levels"][str(n)],
            "reused level does not match the source record",
        )
        same_prefix(data["comparisons"][str(n)], "recontact")


def audit(work):
    earlier = checked_closing(work)
    result = compare_trial(
        work, FLOOR, destination, fixed, location, "recontact", earlier["driver_sha256"]
    )
    result["reused"] = {str(n): k for n, k in common_choice().items()}
    result["sources_sha256"] = {k: sha(f) for k, f in SOURCES.items()}
    check_reuse(result)
    require(earlier == checked_closing(work), "changed source records")
    return result


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("work", type=Path)
    cli.add_argument("out", type=Path)
    cli.add_argument("--check", action="store_true")
    args = cli.parse_args()
    data = audit(args.work.resolve())
    if args.check:
        require(data == read(args.out), "changed fixed floor result")
    else:
        save(args.out, data)
    print(data["verdict"])
