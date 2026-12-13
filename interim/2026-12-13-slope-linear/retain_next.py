"""Check the first attempted increment beyond generation 20 independently."""

import argparse
import gzip
import json
from pathlib import Path

from compare import canonical, events, load, require
from retain import NEXT_DIGEST, check
from retain_audit import WIDTH, check_settings, reference_trace, separate, summarize
from span_fields import state

START = 0.962890625
END = START + WIDTH


def failed_trial(reference):
    rows, point = summarize(reference, START)
    require(
        len(rows) == 1
        and point == START
        and rows[0]["target"] == END
        and rows[0]["newton"] == 35
        and rows[0]["verdict"] == "newton"
        and rows[0]["force"] > 1e-8
        and len(reference) == 73
        and reference[-1]["reason"].endswith(
            "material force residual=1.194787617707314e-8"
        ),
        "wrong baseline rejection",
    )
    return rows[0]


def compare(reference, trial):
    original = failed_trial(reference)
    first, *body, outcome = trial
    require(
        first["kind"] == "source"
        and first["result"] == NEXT_DIGEST
        and outcome["kind"] == "outcome",
        "wrong probe",
    )
    check_settings(first["settings"])
    steps, prefix, restarts = separate(body, reference)
    rows, last = summarize(steps, START)
    count = sum(row["verdict"] == "ok" for row in rows)
    require(
        rows[0]["target"] == END
        and rows[0]["start"] == START
        and len(rows) == outcome["attempts"]
        and count == outcome["accepted"] <= 1
        and last == outcome["progress"]
        and all(r["verdict"] != "ok" for r in rows[:-1]),
        "unexpected continuation",
    )
    return {
        "baseline": original,
        "candidate": rows,
        "identical_prefix_events": prefix,
        "restarts": len(restarts),
        "retained": sum(e["retain"] for e in restarts),
        "accepted_full_increment": last == END,
    }


def audit(job, archive, work, output, verify):
    meta = check(work, 20)
    require(load(work / "build.json") == meta, "changed build")
    trial = events(work / "retain.jsonl")
    require(
        trial[0]["binary"] == meta["binary"]
        and trial[0]["settings"] == load(job / "inputs/case.json")["settings"],
        "changed probe",
    )
    reference, _, pointer = reference_trace(job, archive, following=True)
    require(pointer["checkpoint_sha256"] == NEXT_DIGEST, "different target")
    summary = compare(reference, trial)
    state(work / "candidate-fields.json", trial[-1]["state"], end=trial[-1]["progress"])
    if not verify:
        output.mkdir()
    for name, rows in (("reference", reference), ("candidate", trial)):
        payload = b"".join(canonical(item) + b"\n" for item in rows)
        path = output / (name + ".jsonl.gz")
        if verify:
            require(gzip.decompress(path.read_bytes()) == payload, "changed events")
        else:
            path.write_bytes(gzip.compress(payload, mtime=0))
    for name, record in (("summary", summary), ("build", meta)):
        path = output / (name + ".json")
        data = (json.dumps(record, indent=2, allow_nan=False) + "\n").encode()
        if verify:
            require(path.read_bytes() == data, "changed " + name)
        else:
            path.write_bytes(data)
    print(summary)


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    for key in ("job", "archive", "work", "output"):
        cli.add_argument(key, type=Path)
    cli.add_argument("--check", action="store_true")
    args = cli.parse_args()
    audit(args.job, args.archive, args.work, args.output, args.check)
