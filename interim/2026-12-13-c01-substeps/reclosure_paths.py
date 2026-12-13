"""Audit all phase and per-level contributions to reclosure errors, D versus G, H and I."""

import argparse
from pathlib import Path

import numpy as np
from boundary_audit import split_trials
from boundary_reaction import compare_measurements
from dissipation_carry import measure as dissipation
from fixed_reclosure import (
    CLOSING,
    FIXED,
    FLOOR,
    changed,
    check_reuse,
    checked_closing,
    destination,
    fine_folder,
    fixed,
    location,
    refined,
)
from mid_reclosure import MID, checked_mid, folder, midpoint
from reaction import phases, series
from recontact_analysis import schedule
from recontact_floor import checked_trial
from uniform import HERE, LEVELS, read, require, save, sha


def compare(work, path, where, make):
    previous = checked_trial(work, FLOOR)
    current = read(path)
    before, a = series(work, previous, destination, changed)
    after, b = series(work, current, where, make)
    split = phases(np.concatenate([before, after]))
    prior = read(HERE / "recontact-analysis.json")
    require(
        prior["after_sha256"] == sha(FLOOR) and prior["split"] == split,
        "different control",
    )
    effects = compare_measurements(a, previous, b, current, split)
    for key, item in prior["margin_millinewton_squared"].items():
        require(
            item["after"] == effects["margin_millinewton_squared"][key]["before"],
            "different baseline margin",
        )
    return {
        "baseline_sha256": sha(FLOOR),
        "source_sha256": sha(path),
        "schedules": {
            str(n): schedule(
                split_trials(destination(work, n), previous["levels"][str(n)])[
                    "recontact"
                ],
                split_trials(where(work, n), current["levels"][str(n)])["recontact"],
            )
            for n in LEVELS
        },
        "reaction": effects,
        "plastic_dissipation": dissipation(work, path, where),
    }


def audit(work):
    checked_closing(work)
    check_reuse(read(FIXED))
    checked_mid(work)
    return {
        "G": compare(work, CLOSING, fine_folder, refined),
        "H": compare(work, FIXED, location, fixed),
        "I": compare(work, MID, folder, midpoint),
    }


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("work", type=Path)
    cli.add_argument("output", type=Path)
    cli.add_argument("--check", action="store_true")
    args = cli.parse_args()
    scores = audit(args.work.resolve())
    if args.check:
        require(scores == read(args.output), "different phase scores")
    else:
        save(args.output, scores)
