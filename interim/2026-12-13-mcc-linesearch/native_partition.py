"""Check native midpoint refinements against archived fixed partitions and 256x."""

import argparse
import hashlib
import json
import math
from collections import Counter
from pathlib import Path

from batch import HERE, LEVELS, ORDER, check, inputs, require, run, save
from doubling import LIMIT, changes, choose
from entry_doubling import source
from other_points import other_inputs
from study import payload

GROUPS = ("p9", "p20-pair", "p20-other")


def digest(raw):
    return hashlib.sha256(raw).hexdigest()


def read(path):
    return json.loads(path.read_bytes())


def samples(work, group):
    if group == "p9":
        return [c for c, _ in inputs()]
    if group == "p20-pair":
        return [c for c, _ in source()[0]]
    require(group == "p20-other", "unknown sample")
    return other_inputs(work / "nc-entry/inputs", work / "nc-capture")[0]


def fixed(work, group, items):
    """Load records by the pinned input and output digests, independently of the new run."""
    series = {}
    if group == "p9":
        levels = read(HERE / "comparison.json")["manifest"]["levels"]
        levels["256"] = read(HERE / "doubling.json")["references"]["256"]
    elif group == "p20-pair":
        levels = read(HERE / "entry-doubling.json")["levels"]
        _, series[1] = source()
    else:
        levels = read(HERE / "other-points.json")["levels"]
    for f in (*LEVELS, 256):
        if f in series:
            continue
        if group == "p20-other":
            path = work / "nc-other" / f"other-{f}.jsonl"
        elif group == "p9":
            path = work / (
                "nc-doubling/reference-256.jsonl"
                if f == 256
                else f"nc-batch/level-{f}.jsonl"
            )
        else:
            path = (
                work
                / "nc-entry-doubling"
                / ("reference-256.jsonl" if f == 256 else f"entry-{f}.jsonl")
            )
        meta = levels[str(f)]
        requests = [dict(row, count=row["count"] * f) for row in items]
        raw = path.read_bytes()
        require(
            digest(raw) == meta["outputs"]
            and digest(payload(requests)) == meta["inputs"],
            "different fixed points",
        )
        series[f] = check(requests, raw)
    return series


def verify_selection(item, index, output, series):
    """Check the selected update using only the permitted refinement levels."""
    require(
        output["id"] == item["id"]
        and output["point"] == item["point"]
        and output["index"] == index,
        "wrong request",
    )
    factor, cost, _ = choose(series)
    sequence = LEVELS[: LEVELS.index(factor) + 1] if factor else LEVELS
    prior = None
    for f, attempt in zip(sequence, output["attempts"], strict=True):
        row = series[f]
        require(
            attempt["substeps"] == f * item["count"]
            and attempt["error"] == row["error"],
            "wrong partition or error",
        )
        delta = attempt["change"]
        if not prior or row["error"]:
            require(delta is None, "comparison crossed a failure")
        else:
            expected = changes(prior, row)
            require(
                delta is not None
                and delta.keys() == expected.keys()
                and all(
                    math.isclose(delta[k], v, rel_tol=1e-12, abs_tol=1e-18)
                    for k, v in expected.items()
                ),
                "wrong partition change",
            )
        prior = row if row["error"] is None else None
    selected = output["selected"]
    if factor is None:
        require(selected is None, "unverified selection")
        return None, cost * item["count"]
    require(
        selected == {k: series[factor][k] for k in ("update", ORDER)},
        "different selected state or tangent",
    )
    return factor, cost * item["count"]


def verify(item, index, output, series):
    factor, cost = verify_selection(item, index, output, series)
    return factor, cost, changes(series[factor], series[256]) if factor else None


def audit(work, folder, group, exe=None):
    items = samples(work, group)
    series = fixed(work, group, items)
    path = folder / (group + ".jsonl")
    fingerprint = digest(payload(items))
    if exe:
        require(not path.exists(), "existing run")
        raw, sent = run(exe, items)
        require(sent == fingerprint, "wrong native request stream")
        with path.open("xb") as stream:
            stream.write(raw)
    data = path.read_bytes()
    require(data.endswith(b"\n"), "truncated native run")
    rows = list(map(json.loads, data.splitlines()))
    count = Counter()
    requested = stops = within = 0
    peak = {}
    for i, (item, row) in enumerate(zip(items, rows, strict=True)):
        records = {f: values[i] for f, values in series.items()}
        factor, cost, errors = verify(item, i, row, records)
        count[str(factor)] += 1
        requested += cost
        stops += int(records[1]["error"] is not None)
        if errors is not None:
            within += int(max(errors.values()) <= LIMIT)
            for k, v in errors.items():
                if k not in peak or peak[k]["value"] < v:
                    peak[k] = {"value": v, "id": item["id"], "point": item["point"]}
    return {
        "inputs": fingerprint,
        "outputs": digest(data),
        "examples": len(items),
        "base_failures": stops,
        "choices": dict(count),
        "requested_substeps": requested,
        "within_target": within,
        "peak": peak,
    }


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    for name in ("work", "folder", "report"):
        cli.add_argument(name, type=Path)
    flags = cli.add_mutually_exclusive_group(required=True)
    flags.add_argument("--run", type=Path)
    flags.add_argument("--check", action="store_true")
    a = cli.parse_args()
    if a.run:
        require(not a.report.exists(), "new report required")
        a.folder.mkdir()
    summary = {"limit": LIMIT, "denominator": 256, "groups": {}}
    for name in GROUPS:
        result = audit(a.work, a.folder, name, a.run)
        summary["groups"][name] = result
        print(
            name,
            result["examples"],
            result["choices"],
            result["within_target"],
            flush=True,
        )
    if a.check:
        require(summary == read(a.report), "different native results")
    else:
        save(a.report, summary)
