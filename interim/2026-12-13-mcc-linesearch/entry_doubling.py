"""Apply the frozen P9 partition policy to the four available P20 parent states."""

import argparse
import hashlib
import json
from pathlib import Path

from batch import HERE, LEVELS, check, encode, inputs, require, run, save, sha
from doubling import CONTROL, LIMIT, changes, decide, reference, summarize
from study import payload

SOURCE = HERE.with_name("2026-12-13-nc-entry") / "evidence"
ENTRIES = "53dc166fe84eda33e1bd26a117c22cc02358758b2f5b56cb3b48905a57e8a6f1"
BASELINE = "9646264057ad61d25b48dd2a477421bf88b75604f978b9286bbae6ecb8adde3c"


def identity(request):
    # IDs, point indices and insertion order do not change the constitutive call.
    fields = {k: request[k] for k in ("state", "law", "strain", "count")}
    return json.dumps(fields, sort_keys=True, allow_nan=False, separators=(",", ":"))


def source():
    records = SOURCE / "entry.jsonl"
    control = SOURCE / "control.jsonl"
    require(sha(records) == ENTRIES and sha(control) == BASELINE, "changed P20 inputs")
    entries = list(map(json.loads, records.read_bytes().splitlines()))
    require(
        [(e["trial"], e["mesh_point"]) for e in entries]
        == [(t, i) for t in range(1407, 1411) for i in (272, 351)],
        "unexpected parent order",
    )
    cases = []
    for e in entries:
        request = e["request"]
        require(
            e["input_sha256"] == hashlib.sha256(encode(request).encode()).hexdigest()
            and request["point"] == e["mesh_point"]
            and request["count"] == 1
            and e["perturbation"] is None
            and e["kind"] == "predictor_after_repartition",
            "unrecognized predictor",
        )
        cases.append(request)
    raw = control.read_bytes()
    rows = check(cases, raw)
    require(all(r["error"] is None for r in rows), "unexpected original failure")
    return [(r, None) for r in cases], rows


def audit(folder, exe=None):
    calls, original = source()
    meta = json.loads((HERE / "comparison.json").read_bytes())["manifest"]
    if exe is not None:
        require(sha(exe) == meta["binary"], "wrong original probe")
        folder.mkdir()
    records = {1: original}
    logs = {"1": {"outputs": BASELINE}}
    for f in LEVELS[1:]:
        cases = [dict(row, count=row["count"] * f) for row, _ in calls]
        path = folder / f"entry-{f}.jsonl"
        request = hashlib.sha256(payload(cases)).hexdigest()
        if exe is not None:
            raw, sent = run(exe, cases)
            require(sha(exe) == meta["binary"] and sent == request, "changed probe")
            with path.open("xb") as stream:
                stream.write(raw)
        records[f] = check(cases, path.read_bytes())
        logs[str(f)] = {"inputs": request, "outputs": sha(path)}
    selected = decide(calls, records)
    decision = folder / "selection.json"
    if exe is not None:
        save(decision, selected)
    require(selected == json.loads(decision.read_bytes()), "different choices")
    for f in CONTROL:
        records[f], logs[str(f)] = reference(folder, exe, meta, calls, f)
    details = []
    for i, c in enumerate(selected):
        ref = records[256][i]
        detail = dict(c)
        for name, f in (
            ("original", 1),
            ("chosen", c["factor"]),
            ("fixed_16", 16),
            ("fixed_128", 128),
        ):
            detail[name] = (
                changes(records[f][i], ref)
                if f is not None
                and records[f][i]["error"] is None
                and ref["error"] is None
                else None
            )
        details.append(detail)
    p9 = {identity(c) for c, _ in inputs()}
    keys = {identity(c) for c, _ in calls}
    return {
        "entry_sha256": ENTRIES,
        "probe_sha256": meta["binary"],
        "limit": LIMIT,
        "selection_sha256": sha(decision),
        "denominator_factor": CONTROL[-1],
        "levels": logs,
        "unique_inputs": len(keys),
        "shared_with_p9": len(keys & p9),
        "scores": summarize(calls, records, list(range(len(calls))), selected),
        "entries": details,
    }


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("folder", type=Path)
    cli.add_argument("report", type=Path)
    control = cli.add_mutually_exclusive_group()
    control.add_argument("--run", type=Path)
    control.add_argument("--check", action="store_true")
    args = cli.parse_args()
    result = audit(args.folder, args.run)
    if args.check:
        require(result == json.loads(args.report.read_bytes()), "different P20 result")
    else:
        save(args.report, result)
    print(result["scores"]["selections"])
