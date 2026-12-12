"""Check whether halving proposals saved equilibria without changing accepted states."""

import argparse
import json
from collections import Counter
from pathlib import Path

from paths import ROUTES, load, require, sha, write
from score import compact, metrics, stable


def would_shorten(p, minimum):
    value = p["forecast"]
    if not value or value.get("friction_event") is not None:
        return False
    return (p["to"] - p["from"]) / 2 >= minimum and bool(metrics(value)[2])


def compare(work, short, name, observer, baseline):
    where = short / name
    folder = where / "run"
    measured = load(folder / "stage-results.json")
    control = load(work / name / "control.json")
    before = baseline["routes"][name]
    require(
        sha(work / name / "control.json") == before["control_sha256"], "control changed"
    )
    require(
        measured["provenance"]["solver_binary_sha256"] == sha(observer),
        "changed observer",
    )
    require(measured["complete"] and control["complete"], "unfinished calculation")
    require(measured["case"] == control["case"], "changed operating conditions")
    require(
        sha(where / "case.json") == sha(work / name / "case.json")
        and sha(where / "system.json") == sha(work / name / "system.json"),
        "different initial inputs",
    )
    minimum = control["case"]["settings"]["minimum_increment"]
    source = work / name / "run" / "forecast.jsonl"
    require(sha(source) == before["forecast_sha256"], "forecast changed")
    original = list(map(json.loads, source.read_bytes().splitlines()))
    proposed = list(
        map(json.loads, (folder / "forecast.jsonl").read_bytes().splitlines())
    )
    require(len(proposed) <= 2065, "charged proposal cap")
    flags = [p.pop("shorten") for p in proposed]
    require(
        all(
            type(s) is bool and s == would_shorten(p, minimum)
            for s, p in zip(flags, proposed, strict=True)
        ),
        "wrong branch",
    )
    # Both examples are fully re-solved. A shortcut must not change any
    # proposal coordinate, parent hash, component, event or refusal.
    require(proposed == original, "different candidate trajectory")
    control_trials = [a for a in control["attempts"] if a["stage"] == "probe"]
    solved = [a for a in measured["attempts"] if a["stage"] == "probe"]
    retained = []
    saved = []
    for i, (trial, shrink, p) in enumerate(
        zip(control_trials, flags, proposed, strict=True)
    ):
        require(
            trial["progress_from"] == p["from"] and trial["progress_to"] == p["to"],
            "trial order",
        )
        if not shrink:
            retained.append(trial)
            continue
        audit = trial["joint_path_error"]
        require(
            not trial["accepted"]
            and trial["committed_state_unchanged_on_rejection"]
            and audit["reject"]
            and not audit.get("friction_event_target"),
            "not a pure budget rejection",
        )
        require(
            audit["proposed_increment"] == (p["to"] - p["from"]) / 2, "different retry"
        )
        retry = control_trials[i + 1]
        require(
            retry["progress_from"] == p["from"]
            and retry["progress_to"] < p["to"]
            and proposed[i + 1]["parent_sha256"] == p["parent_sha256"],
            "invalid retry",
        )
        saved.append(i + 1)
    require(len(solved) == len(retained), "unexpected new equilibria")
    require(
        all(compact(a) == compact(b) for a, b in zip(retained, solved, strict=True)),
        "retained attempts changed",
    )
    # Comparing the entire normalized result also covers rejected trials,
    # frame reports, intermediate linear solves, the prime and geostatic stages.
    control["attempts"] = [
        t for t in control["attempts"] if t["stage"] != "probe"
    ] + retained
    digest = stable(measured)
    trimmed = stable(control)
    require(trimmed == digest, "changed solution or attempt history")
    count = Counter("accepted" if a["accepted"] else "rejected" for a in solved)
    return {
        "charged_proposals": len(proposed),
        "original_attempts": len(control_trials),
        "solved_attempts": len(solved),
        "accepted": count["accepted"],
        "rejected": count["rejected"],
        "halved_ids": saved,
        "stable_sha256": digest,
        "trimmed_control_sha256": trimmed,
        "result_sha256": sha(folder / "stage-results.json"),
        "decisions_sha256": sha(folder / "forecast.jsonl"),
    }


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    for param in ("baseline", "work", "short", "experiment", "output"):
        cli.add_argument(param, type=Path)
    args = cli.parse_args()
    original = load(args.baseline)
    manifest = load(args.experiment / "experiment.json")
    require(manifest["shorten"], "no proposal hook")
    require(
        all(sha(args.experiment / k) == h for k, h in manifest["sources"].items()),
        "source changed",
    )
    import os

    binary = (
        args.experiment
        / "target/release/examples"
        / (
            "joint_pretrial_observer.exe"
            if os.name == "nt"
            else "joint_pretrial_observer"
        )
    )
    rows = {k: compare(args.work, args.short, k, binary, original) for k in ROUTES}
    for name, row in rows.items():
        print(
            name,
            row["charged_proposals"],
            row["solved_attempts"],
            len(row["halved_ids"]),
        )
    write(
        args.output,
        {
            "observer": sha(binary),
            "baseline": sha(args.baseline),
            "experiment": manifest,
            "routes": rows,
        },
    )
