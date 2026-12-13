"""Compare the fixed 3N/64 schedule with the previous two C-01 release experiments."""

import argparse
import json
from pathlib import Path

from assess import STAGES
from boundary_audit import split_trials
from current_audit import replay
from fixed_transfer import (
    HERE,
    LEVELS,
    NINETY,
    ROUTES,
    case,
    contrast,
    folder,
    read,
    require,
    same_prefix,
    save,
    sha,
    stage_verdict,
    validated,
)
from reaction import evaluate, phases, series
from volume_path import audit_history, level_dir

REFERENCES = {
    "original": (
        "reload.json",
        "c417160596c9809a3145a042aa368a3337e7afd7831457e48a3f0254188c69a4",
    ),
    "alternate": (
        "reload-pair.json",
        "9ac905f438616177bf92d605268d2751f0b2836f52681a11e9beabfe2d3f93f9",
    ),
}
ORIGINAL_SHA = "04547c25bd816f5a790ce423d4cd51cf9fb782ded28c0b5ec107eb58138c474d"


def controls(route):
    filename, expected = REFERENCES[route]
    file = HERE / filename
    prior = read(file)
    require(sha(file) == expected, "changed reload evidence")
    old = prior["report"] if route == "alternate" else prior
    new_file = HERE / f"fixed-transfer-{route}.json"
    new = read(new_file)
    require(
        new["route"] == route
        and new["baseline_sha256"] == sha(NINETY)
        and new["driver_sha256"] == read(NINETY)["driver_sha256"]
        and stage_verdict(new) == new["verdict"],
        "wrong transfer or verdict",
    )
    expected_new = (
        ORIGINAL_SHA
        if route == "original"
        else "6fcbfac8f996d930703a8717ecd310ff70360ef79f794d462a7df1166c96624b"
    )
    require(sha(new_file) == expected_new, "changed fixed-schedule report")
    return prior["driver_sha256"], old, new


def transition(before, after, index):
    require(
        index is not None
        and 1 <= index <= min(len(before), len(after))
        and before[: index - 1] == after[: index - 1],
        "invalid first difference",
    )
    a, b = json.loads(before[index - 1]), json.loads(after[index - 1])
    require(
        a["stage"] == b["stage"] == "open"
        and a["from"] == b["from"]
        and a["to"] == b["to"]
        and a != b,
        "different trial coordinate",
    )

    def decision(t):
        return {
            "accepted": t["accepted"],
            "reason": t["reason"],
            "rolled_back": t["rolled_back"],
            "event": t["path"]["event"],
            "next": t["path"]["next"],
        }

    return {
        "trial": index,
        "from": a["from"],
        "to": a["to"],
        "earlier": decision(a),
        "fixed": decision(b),
    }


def study(work, prior_work, route):
    driver, old, new = controls(route)
    require(
        new["driver_sha256"] == validated(work)["driver_sha256"], "wrong executable"
    )
    require(
        new["verdict"]["complete"], "retain incomplete result without full comparisons"
    )
    trials = {}
    for n in LEVELS:
        key = str(n)
        p = level_dir(prior_work, route, n, True)
        q = folder(work, route, n)
        a, b = old["levels"][key], new["levels"][key]
        require(sha(p / "input.json") == a["input_sha256"], "changed old input")
        h = replay(q, b)
        diff = contrast(p, a, q, b, h)
        same_prefix(diff, "open")
        record = {
            "before": a["attempts"],
            "after": b["attempts"],
            "difference": b["attempts"] - a["attempts"],
            "first_opening_change": transition(
                split_trials(p, a)["open"],
                split_trials(q, b)["open"],
                diff["trials"]["open"]["first_different_trial"],
            ),
            "by_stage": diff["trials"],
            "changed_fields_by_stage": diff["changed_fields_by_stage"],
            "volume": audit_history(q, b),
        }
        if route == "alternate":
            reference = controls("original")[2]["levels"][key]
            common = contrast(folder(work, "original", n), reference, q, b, h)
            same_prefix(common, "reverse")
            record["same_before_reversal"] = sum(
                common["trials"][s]["after"] for s in STAGES[:4]
            )
        trials[key] = record
    status, reaction = series(
        work, new, lambda w, n: folder(w, route, n), lambda n: case(route, n)
    )
    split = phases(status)
    return {
        "route": route,
        "old_sha256": REFERENCES[route][1],
        "new_sha256": sha(HERE / f"fixed-transfer-{route}.json"),
        "old_driver_sha256": driver,
        "new_driver_sha256": new["driver_sha256"],
        "old_verdict": stage_verdict(old),
        "new_verdict": new["verdict"],
        "levels": trials,
        "split": split,
        "reaction": evaluate(
            reaction, split, new["fields"]["reaction"]["by_stage"]["recontact"]
        ),
        "previous_reaction": old["fields"]["reaction"]["by_stage"]["recontact"],
    }


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("work", type=Path)
    cli.add_argument("prior_work", type=Path)
    cli.add_argument("route", choices=ROUTES)
    cli.add_argument("--check", action="store_true")
    args = cli.parse_args()
    value = study(args.work.resolve(), args.prior_work.resolve(), args.route)
    output = HERE / f"fixed-comparison-{args.route}.json"
    if args.check:
        require(read(output) == value, "changed comparison")
    else:
        save(output, value)
    print(value["new_verdict"], value["split"])
