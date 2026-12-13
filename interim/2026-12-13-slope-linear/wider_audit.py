"""Check both wider cutbacks against a frozen parent and the managed case."""

import argparse
import json
import re
from itertools import islice
from pathlib import Path

import late_switch
import wider
from compare import canonical, events, load, require
from experiment import PREVIOUS, replay
from late_switch_audit import PARENT, START, attempt, fields, verified_settings
from recheck_audit import write
from retain_audit import normalized

TARGETS = (4072 / 4096, 4070 / 4096, 4069 / 4096)
RECEIPT = PREVIOUS / "compensated-r500-input.json"


def configuration(original):
    settings = verified_settings(original, denser=True)
    settings["linear_solver"]["options"]["compensate_after_restarts"] = 3
    return settings


def inputs(case, original):
    receipt = load(RECEIPT)
    meta = load(case / "job.json")
    expected = {
        "inputs/" + name: receipt["files_sha256"][name]
        for name in ("case.json", "mesh.json", "ground.json")
    }
    expected["solver/soil-fem-3d.exe"] = receipt["identity"]["solver_binary_sha256"]
    require(
        meta["job_id"] == receipt["job_id"] == load(case / "status.json")["job_id"]
        and meta["binding"]["identity"] == receipt["identity"]
        and meta["binding"]["files_sha256"] == expected
        and meta["binding"]["parent_job_id"] is None
        and meta["binding"]["checkpoint_interval"] == 8
        and all(replay.sha(case / key) == value for key, value in expected.items())
        and load(case / "inputs/case.json")["settings"] == configuration(original),
        "changed managed case",
    )
    return receipt["job_id"]


def controls(history):
    previous = history[:1719]
    counts = [x["kind"] for x in previous]
    completed = [x["linear_solve"]["iterations"] for x in previous if x["linear_solve"]]
    require(
        len(history) == 1770
        and previous[-1]["progress"] == START
        and counts[-1] == "accepted"
        and counts.count("accepted") == 94
        and counts.count("rejected") == 5
        and all("GMRES" not in (x["reason"] or "") for x in previous)
        and max(completed) == 1001,
        "earlier intervention possible",
    )
    return history[1719:1749]


def match(body, baseline, index):
    target = TARGETS[index]
    ref = baseline[(0, 7, 30)[index] : (7, 30, 51)[index]]
    result, end, _ = attempt(ref, target)
    count = (6, 22, 20)[index]
    require(
        len(ref) == count + 1
        and result["verdict"] == "gmres"
        and end == START
        and all(
            not e["linear_solve"] or e["linear_solve"]["iterations"] <= 1500
            for e in ref
        )
        and list(map(normalized, body[:count])) == list(map(normalized, ref[:-1])),
        "different pre-switch progress",
    )
    return {"matched_events": count, "original_reason": ref[-1]["reason"]}


def compare(trace, baseline, original, binary, *, prefix=False, coordinates=False):
    limit = 3 if coordinates else 2
    require(len(baseline) == (51 if coordinates else 30), "wrong control length")
    source, *rows = trace
    require(
        canonical(source)
        == canonical(
            {
                "kind": "source",
                "input": late_switch.FAILED,
                "parent": PARENT,
                "binary": binary,
                "mode": "coordinates" if coordinates else wider.MODE,
                "ordering": "natural",
                "settings": configuration(original),
            }
        ),
        "different input, state or settings",
    )
    if prefix:
        require(len(rows) == 6, "wrong prefix length")
        return match(rows, baseline, 0)
    require(rows and rows[-1]["kind"] == "outcome", "no complete outcome")
    outcome = rows.pop()
    terminals = [
        i + 1 for i, x in enumerate(rows) if x["kind"] in ("accepted", "rejected")
    ]
    require(
        1 <= len(terminals) <= limit
        and terminals[-1] == len(rows)
        and (len(terminals) == limit or rows[-1]["kind"] == "accepted")
        and all(rows[i - 1]["kind"] == "rejected" for i in terminals[:-1]),
        "invalid cutback order",
    )
    records = []
    begin = 0
    for i, stop in enumerate(terminals):
        body = rows[begin:stop]
        baseline_info = match(body, baseline, i)
        result, end, solves = attempt(body, TARGETS[i])
        # The original solve exhausted all 3,000 iterations. This run cannot
        # diverge from it before the first restart with modified settings.
        next_event = body[baseline_info["matched_events"]]
        require(
            (next_event["kind"] == "rejected" and result["verdict"] == "gmres")
            or (
                next_event["kind"] == "linear_solved"
                and next_event["linear_solve"]["iterations"] > 1500
            ),
            "changed solve before first possible intervention",
        )
        accepted = result["verdict"] == "ok"
        require(
            accepted == (body[-1]["kind"] == "accepted")
            and 0 <= result["newton"] <= 35
            and end == (TARGETS[i] if accepted else START),
            "inconsistent increment",
        )
        records.append(
            {
                **baseline_info,
                **result,
                "reason": body[-1]["reason"],
                "iterations": [s["iterations"] for s in solves],
                "switched_at_newton": [
                    j for j, s in enumerate(solves) if s["iterations"] > 1500
                ],
            }
        )
        begin = stop
    final = rows[-1]
    require(
        outcome["accepted"] is accepted
        and outcome["reason"] == final["reason"]
        and outcome["newton"] == final["newton_iteration"]
        and outcome["force"] == final["relative_force_residual"]
        and outcome["progress"] == end
        and re.fullmatch("[0-9a-f]{64}", outcome["state"])
        and (outcome["state"] != PARENT) == accepted,
        "changed final state or outcome",
    )
    return {
        "attempts": records,
        "end": end,
        "state": outcome["state"],
        "accepted": accepted,
    }


def audit(job, work, case, output, verify, prefix):
    late_switch.validate(job)
    build = wider.check(work)
    require(load(work / "build.json") == build, "changed build")
    original = load(job / "inputs/case.json")["settings"]
    job_id = inputs(case, original)
    baseline = controls([e["progress"] for e in events(job / "progress.jsonl")])
    path = work / "wider.jsonl"
    if prefix:
        with path.open("rb") as handle:
            lines = list(islice(handle, 7))
        require(all(x.endswith(b"\n") for x in lines), "truncated prefix")
        trace = [json.loads(x) for x in lines]
    else:
        trace = events(path)
    summary = compare(trace, baseline, original, build["binary"], prefix=prefix)
    summary.update(
        original_trace=late_switch.STREAM, managed_job=job_id, prefix_only=prefix
    )
    if not prefix:
        saved = work / "wider-fields.json"
        if summary["accepted"]:
            summary["fields"] = fields(saved, summary["state"], end=summary["end"])
        else:
            require(not saved.exists(), "fields after rejection")
    if not verify:
        output.mkdir()
    for name, data in (("build", build), ("settings", original), ("summary", summary)):
        write(
            output / (name + ".json"),
            (json.dumps(data, indent=2, allow_nan=False) + "\n").encode(),
            verify,
        )
    for name, data in (("original", baseline), ("trial", trace)):
        write(
            output / (name + ".jsonl.gz"),
            b"".join(canonical(e) + b"\n" for e in data),
            verify,
        )
    print(summary)


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    for name in ("job", "work", "case", "output"):
        cli.add_argument(name, type=Path)
    cli.add_argument("--check", action="store_true")
    cli.add_argument(
        "--prefix", action="store_true", help="only check the first six progress events"
    )
    args = cli.parse_args()
    audit(args.job, args.work, args.case, args.output, args.check, args.prefix)
