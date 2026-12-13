"""Reconstruct changes in recontact reactions, separating schedules from field values."""

import argparse
import json
from pathlib import Path

import numpy as np
from boundary_audit import split_trials
from boundary_options import folder, options
from boundary_reaction import CANDIDATE, compare_measurements
from reaction import phases, series
from recontact_floor import changed, checked_trial, destination
from uniform import HERE, LEVELS, read, require, save, sha

FLOOR = HERE / "recontact-floor.json"


def decisions(rows):
    """Keep the accepted trajectory and the actual attempted moves, not Newton diagnostics."""
    trace = []
    accepted = []
    start = 0.0
    for raw in rows:
        r = json.loads(raw)
        require(
            r["stage"] == "recontact"
            and type(r["accepted"]) is bool
            and r["rolled_back"] is not r["accepted"]
            and r["from"] == start
            and start < r["to"] <= 1,
            "broken recontact trial",
        )
        # Preserve equality after JSON round-tripping the first changed move.
        trace.append([start, r["to"], r["accepted"]])
        if r["accepted"]:
            start = r["to"]
            accepted.append(start)
    require(start == 1, "unfinished recontact trace")
    return trace, accepted


def first_difference(before, after):
    """Record the first different move even if both runs later realign."""
    for i, (a, b) in enumerate(zip(before, after), 1):
        if a != b:
            return {"index": i, "before": a, "after": b}
    require(len(before) == len(after), "unpaired trace suffix")
    return None


def schedule(before, after):
    a, x = decisions(before)
    b, y = decisions(after)
    return {
        "first_changed_move": first_difference(a, b),
        "first_changed_accepted_target": first_difference(x, y),
        "accepted": [len(x), len(y)],
        "common_targets": len(set(x).intersection(y)),
        "rejections": [len(a) - len(x), len(b) - len(y)],
    }


def measure(work):
    before, after = read(CANDIDATE), checked_trial(work, FLOOR)
    s, x = series(
        work,
        before,
        lambda w, n: folder(w, n, True),
        lambda n: options(n, reduced=True),
    )
    t, y = series(work, after, destination, changed)
    split = phases(np.concatenate([s, t]))
    prior = read(HERE / "boundary-reaction.json")
    require(
        prior["study_sha256"] == sha(CANDIDATE) and split == prior["split"],
        "different reference",
    )
    margins = compare_measurements(x, before, y, after, split)
    for key, value in prior["margin_millinewton_squared"].items():
        require(
            value["after"] == margins["margin_millinewton_squared"][key]["before"],
            "changed prior margin",
        )
    return {
        "before_sha256": sha(CANDIDATE),
        "after_sha256": sha(FLOOR),
        "schedule": {
            str(n): schedule(
                split_trials(folder(work, n, True), before["levels"][str(n)])[
                    "recontact"
                ],
                split_trials(destination(work, n), after["levels"][str(n)])[
                    "recontact"
                ],
            )
            for n in LEVELS
        },
        **margins,
    }


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("work", type=Path)
    cli.add_argument("output", type=Path)
    args = cli.parse_args()
    save(args.output, measure(args.work.resolve()))
