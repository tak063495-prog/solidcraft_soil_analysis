"""Compare the two ILUT runs through the same published acceptance count."""

import argparse
import hashlib
import json
from itertools import islice
from pathlib import Path

from live_cost import require, sha
from paths import PREVIOUS, progress


def prefix(folder, version, stop):
    diag = progress.diag
    receipt = diag.job_json((PREVIOUS / f"{version}-r300-input.json").read_bytes())
    binding, status = diag.job_header(folder)
    job = status["job_id"]
    require(
        job == receipt["job_id"]
        and binding["identity"] == receipt["identity"]
        and binding["checkpoint_interval"] == 8
        and binding["parent_job_id"] is None,
        "different job or checkpoint interval",
    )
    files = binding["files_sha256"]
    for item in (
        "inputs/mesh.json",
        "inputs/ground.json",
        "inputs/case.json",
        "solver/soil-fem-3d.exe",
    ):
        require(sha(folder / item) == files[item], "job file changed")
    rows = []
    accepted = 0
    with (folder / "progress.jsonl").open("rb") as stream:
        for raw in islice(stream, status["progress_events"]):
            event = diag.job_json(raw)
            row = event["progress"]
            require(
                event["job_id"] == job
                and event["sequence"] == len(rows) + 1
                and event["schema"] == "soil-fem-stages-job-progress/1"
                and row["schema"] == "soil-fem-stage-progress/1"
                and row["stage"] == "geostatic_equilibration",
                "unexpected progress",
            )
            if row["kind"] == "linear_solved":
                row["linear_solve"].pop("elapsed_seconds")
            rows.append(row)
            accepted += row["kind"] == "accepted"
            if accepted == stop:
                break
    require(accepted == stop and stop > 0, "acceptance not published")
    return job, {k: v for k, v in files.items() if k.startswith("inputs/")}, rows


def compare(original, live, stop, *, no_switch=False):
    old, first, rows = prefix(original, "retain" if no_switch else "switch", stop)
    new, second, other = prefix(live, "switch-live", stop)
    if no_switch:
        path = "inputs/case.json"
        before, after = (
            progress.diag.job_json((folder / path).read_bytes())
            for folder in (original, live)
        )
        options = after["settings"]["linear_solver"]["options"]
        require(
            options.pop("ilut", None) == {"drop_tolerance": 0.001, "fill_limit": 200}
            and options.pop("ilut_after_restarts", None) == 3
            and after == before
            and first.pop(path) != second.pop(path),
            "only the two ILUT options may change",
        )
    require(first == second and old != new, "expected separate jobs on the same inputs")
    require(rows == other, "progress changed")
    solves = [r["linear_solve"] for r in rows if r["kind"] == "linear_solved"]
    payload = json.dumps(
        rows, sort_keys=True, separators=(",", ":"), allow_nan=False
    ).encode()
    return {
        **({"original_without_switch": True} if no_switch else {}),
        "original": old,
        "live": new,
        "accepted": stop,
        "load": rows[-1]["progress"],
        "events": len(rows),
        "solves": len(solves),
        "methods": sorted({s["method"] for s in solves}),
        "iterations": sum(s["iterations"] for s in solves),
        "normalized_progress_sha256": hashlib.sha256(payload).hexdigest(),
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("original", type=Path)
    parser.add_argument("live", type=Path)
    parser.add_argument("accepted", type=int)
    parser.add_argument("output", type=Path)
    parser.add_argument("--check", action="store_true")
    parser.add_argument("--no-switch-baseline", action="store_true")
    args = parser.parse_args()
    data = compare(
        args.original, args.live, args.accepted, no_switch=args.no_switch_baseline
    )
    if args.check:
        require(json.loads(args.output.read_bytes()) == data, "different comparison")
    else:
        with args.output.open("x", encoding="utf8", newline="\n") as stream:
            print(json.dumps(data, indent=2, allow_nan=False), file=stream)
    print(data)
