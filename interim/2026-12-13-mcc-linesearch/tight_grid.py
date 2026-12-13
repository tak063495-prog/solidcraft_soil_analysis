"""Recheck all four archived P20 predictors under the isolated tighter local test."""

import argparse
import hashlib
import json
from pathlib import Path

from assembly_inputs import REMAINING, verified
from batch import HERE, check, require, run, save, sha
from dominant_points import FACTORS, POINTS
from entry_doubling import source
from other_points import EXCLUDE, TRIALS, other_inputs
from study import payload

PRIOR = "fbfa47a72e3e93c24bbe4b8036b33c73c018d3cfa137850679deb4607ec0a954"
LEVELS = (1, 16, 128, 256)


def digest(raw):
    return hashlib.sha256(raw).hexdigest()


def grid(inputs, archives):
    items, _, parents = other_inputs(inputs, archives)
    require(
        parents == verified(HERE / "other-points.json", REMAINING)["parents"],
        "changed parents",
    )
    special, _ = source()
    rows = {}
    for item in items:
        rows[item["id"]] = item
    for (item, _), (trial, point) in zip(
        special, ((t, i) for t in TRIALS for i in EXCLUDE), strict=True
    ):
        require(item["point"] == point, "special point")
        rows[f"{trial}/{point}"] = item
    require(len(rows) == 1296 * len(TRIALS), "material coverage")
    return {t: [rows[f"{t}/{i}"] for i in range(1296)] for t in TRIALS}


def previous(table, prior, summary):
    """Only two points per trial are already available at every requested level."""
    cases = []
    keys = []
    for t, items in table.items():
        for point in POINTS:
            base = items[point]
            require(
                base["point"] == point and base["count"] == 1, "different tracked input"
            )
            for f in FACTORS:
                cases.append(dict(base, id=f"{t}/{point}/{f}", count=f))
                keys.append((t, point, f))
    data = payload(cases)
    raw = (prior / "control.jsonl").read_bytes()
    require(
        digest(data) == summary["inputs"]
        and data == (prior / "inputs.jsonl").read_bytes()
        and digest(raw) == summary["control"],
        "different tight probes",
    )
    rows = check(cases, raw)
    return dict(zip(keys, rows, strict=True))


def reunite(cases, prior, rows, trial, factor):
    require(
        len(cases) == 1296 and len(rows) == len(cases) - len(POINTS), "missing calls"
    )
    joined = []
    pos = 0
    for i, case in enumerate(cases):
        require(case["point"] == i, "different point order")
        if i in POINTS:
            row = prior[trial, i, factor]
        else:
            row = rows[pos]
            require(row["index"] == pos, "material output ordering")
            pos += 1
        joined.append(dict(row, index=i))
    return joined


def part(items, prior, folder, binary, trial, factor, exe):
    cases = [dict(item, count=item["count"] * factor) for item in items]
    subset = [c for c in cases if c["point"] not in POINTS]
    target = folder / f"{trial}-{factor}.jsonl"
    receipt = target.with_suffix(".json")
    request = digest(payload(subset))
    create = exe is not None and not receipt.exists()
    if create:
        require(
            not target.exists() and sha(exe) == binary, "unverified results or binary"
        )
        raw, sent = run(exe, subset)
        require(sent == request and sha(exe) == binary, "different input or binary")
        with target.open("xb") as out:
            out.write(raw)
    raw = target.read_bytes()
    rows = reunite(cases, prior, check(subset, raw), trial, factor)
    record = {
        "trial": trial,
        "factor": factor,
        "binary": binary,
        "inputs": request,
        "outputs": digest(raw),
        "new_calls": len(subset),
        "included_prior": list(POINTS),
        "total_substeps_requested": sum(c["count"] for c in cases),
        "errors": [
            {"point": r["index"], "reason": r["error"]}
            for r in rows
            if r["error"] is not None
        ],
    }
    if create:
        save(receipt, record)
    require(json.loads(receipt.read_bytes()) == record, "invalid probe receipt")
    return rows, record


def collect(inputs, archives, prior, folder, exe=None):
    summary = verified(HERE / "tight.json", PRIOR)
    table = grid(inputs, archives)
    known = previous(table, prior, summary)
    if exe is not None:
        folder.mkdir(exist_ok=True)
    log = []
    fields = {}
    for factor in LEVELS:
        for trial, items in table.items():
            if exe is not None and (folder / "stop").exists():
                raise ValueError("stop before next batch")
            rows, record = part(
                items, known, folder, summary["control_binary"], trial, factor, exe
            )
            log.append(record)
            fields[trial, factor] = rows
            if exe is not None:
                print(trial, factor, "errors", len(record["errors"]), flush=True)
    return fields, {
        "prior": PRIOR,
        "criterion": summary["stopping_norm"],
        "batches": log,
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for arg in ("inputs", "archives", "prior", "folder", "output"):
        parser.add_argument(arg, type=Path)
    parser.add_argument("--run", type=Path, metavar="STRICT_PROBE")
    args = parser.parse_args()
    _, report = collect(args.inputs, args.archives, args.prior, args.folder, args.run)
    if args.run:
        save(args.output, report)
    else:
        require(json.loads(args.output.read_bytes()) == report, "changed batch summary")
    print("verified", len(report["batches"]), "batches")


if __name__ == "__main__":
    main()
