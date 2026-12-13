"""Audit the other 1,294 normalized predictor calls per captured P20 parent."""

import argparse
import hashlib
import json
import sys
from pathlib import Path

from batch import HERE, LEVELS, check, require, run, save, sha
from doubling import CONTROL, LIMIT, changes, decide, summarize
from entry_doubling import identity, source
from study import payload

sys.path.insert(0, str(HERE.with_name("2026-12-13-nc-entry")))
from entry import capture_rows, geometry, records
from parent_archive import verify

BINARY = "5d28a94a09dcbf9fe08166eb73e4d3f12cb38fb3935972928bbd05703e51b94c"
TRIALS = range(1407, 1411)
EXCLUDE = (272, 351)


def other_inputs(inputs, archives):
    require(__debug__, "enable Python assertions")
    geom = geometry(inputs)
    ledger = records()
    prior, _ = source()
    seen = {identity(r) for r, _ in prior}
    calls = []
    parents = {}
    exponents = []
    for t in TRIALS:
        start, verdict = ledger[t]
        data, prepared = verify(geom, archives, start, verdict)
        require(
            prepared and verdict["accepted"] and data["points"] == list(EXCLUDE),
            "different start",
        )
        parent = data["parent"]
        rows = capture_rows(geom, parent, start, verdict, range(48 * 27))
        parents[str(t)] = {
            "parent": start["parent_hash"],
            "batch": data["batch_sha256"],
        }
        for i, row in enumerate(rows):
            request = row["request"]
            require(request["point"] == i, "incorrect predictor order")
            item = {
                "id": f"{t}/{i}",
                "point": i,
                "state": request["state"],
                "law": request["law"],
                "strain": request["strain"],
                "count": request["count"],
            }
            if i in EXCLUDE:
                expected = prior[(t - 1407) * 2 + EXCLUDE.index(i)][0]
                require(
                    identity(item) == identity(expected), "different reference point"
                )
                continue
            key = identity(item)
            require(key not in seen, "duplicate material input")
            seen.add(key)
            exponents.append(row["physical_stress_exponent"])
            calls.append(item)
    require(len(calls) == 4 * 1294, "missing predictor")
    return calls, exponents, parents


def solve_level(calls, folder, factor, exe):
    if exe is not None and (folder / "stop").exists():
        raise ValueError("stop before next level")
    cases = [dict(item, count=item["count"] * factor) for item in calls]
    path = folder / f"other-{factor}.jsonl"
    receipt = folder / f"other-{factor}.json"
    request = hashlib.sha256(payload(cases)).hexdigest()
    produce = exe is not None and not receipt.exists()
    if produce:
        require(not path.exists() and sha(exe) == BINARY, "unverified output or probe")
        raw, sent = run(exe, cases)
        require(sent == request and sha(exe) == BINARY, "changed input or probe")
        with path.open("xb") as out:
            out.write(raw)
    raw = path.read_bytes()
    rows = check(cases, raw)
    record = {
        "binary": BINARY,
        "inputs": request,
        "outputs": hashlib.sha256(raw).hexdigest(),
        "errors": sum(row["error"] is not None for row in rows),
    }
    if produce:
        save(receipt, record)
    require(json.loads(receipt.read_bytes()) == record, "wrong level")
    print(factor, record["errors"], "failures", flush=True)
    return rows, record


def analyze(inputs, archives, folder, exe=None):
    items, exponents, parents = other_inputs(inputs, archives)
    if exe is not None:
        require(sha(exe) == BINARY, "unrecognized material probe")
        folder.mkdir(exist_ok=True)
    logs = {}
    series = {}
    for f in LEVELS:
        series[f], logs[str(f)] = solve_level(items, folder, f, exe)
    calls = [(r, row["error"]) for r, row in zip(items, series[1], strict=True)]
    selected = decide(calls, series)
    record = folder / "selected.json"
    if exe is not None and not record.exists():
        save(record, selected)
    require(json.loads(record.read_bytes()) == selected, "changed partition choice")
    for f in CONTROL:
        series[f], logs[str(f)] = solve_level(items, folder, f, exe)
    idx = list(range(len(items)))
    groups = {
        "all": idx,
        "below_binary64": [i for i in idx if exponents[i] < -1074],
        "repartitioned": [i for i in idx if items[i]["count"] > 1],
    }
    return {
        "parents": parents,
        "exponent_range": [min(exponents), max(exponents)],
        "below_binary64": [items[i]["id"] for i in groups["below_binary64"]],
        "small_pressure_cases": [
            {
                "id": items[i]["id"],
                "exponent": exponents[i],
                "base_count": items[i]["count"],
                "selected": selected[i]["factor"],
                "differences": {
                    str(f): changes(series[f][i], series[256][i])
                    if series[f][i]["error"] is None and series[256][i]["error"] is None
                    else None
                    for f in (*LEVELS, 128)
                },
            }
            for i in groups["below_binary64"]
        ],
        "repartitioned": [items[i]["id"] for i in groups["repartitioned"]],
        "levels": logs,
        "selection_sha256": sha(record),
        "limit": LIMIT,
        "groups": {
            name: summarize(calls, series, ids, selected)
            for name, ids in groups.items()
        },
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for key in ("inputs", "archives", "folder", "summary"):
        parser.add_argument(key, type=Path)
    mode = parser.add_mutually_exclusive_group()
    mode.add_argument("--run", type=Path)
    mode.add_argument(
        "--summarize",
        action="store_true",
        help="save a report from verified files without solving",
    )
    opt = parser.parse_args()
    data = analyze(opt.inputs, opt.archives, opt.folder, opt.run)
    if opt.run or opt.summarize:
        save(opt.summary, data)
    else:
        require(data == json.loads(opt.summary.read_bytes()), "different audit")
    for label, row in data["groups"].items():
        print(
            label,
            row["count"],
            row["selections"],
            row["methods"]["selected"]["within_target"],
        )
