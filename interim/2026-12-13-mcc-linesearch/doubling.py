"""Choose a partition without the two finer MCC levels, then audit both references."""

import argparse
import hashlib
import json
from collections import Counter
from pathlib import Path

from batch import HERE, LEVELS, ORDER, PC, STRESS, check, require, run, save, sha
from study import load, payload, peak, relative

KEYS = {"stress": STRESS, "pressure": PC, "tangent": ORDER}
LIMIT = 1e-3
CONTROL = (128, 256)


def changes(row, ref):
    require(row["error"] is None and ref["error"] is None, "failed pair")
    return {k: relative(row, ref, field) for k, field in KEYS.items()}


def choose(series):
    """Require two consecutive successful factors within the three-component limit."""
    cost = 0
    previous = None
    for factor in LEVELS:
        current = series[factor]
        cost += factor
        if current["error"] is not None:
            previous = None
            continue
        if previous is not None:
            delta = changes(previous, current)
            if max(delta.values()) <= LIMIT:
                return factor, cost, delta
        previous = current
    return None, cost, None


def decide(calls, records):
    result = []
    for i, (item, original_error) in enumerate(calls):
        factor, cost, delta = choose({f: records[f][i] for f in LEVELS})
        result.append(
            {
                "id": item["id"],
                "point": item["point"],
                "original_failure": original_error is not None,
                "factor": factor,
                "requested_substeps": cost * item["count"],
                "last_change": delta,
            }
        )
    return result


def reference(folder, exe, meta, calls, factor):
    require(factor in CONTROL, "unexpected audit factor")
    cases = [dict(item, count=item["count"] * factor) for item, _ in calls]
    path = folder / f"reference-{factor}.jsonl"
    request = hashlib.sha256(payload(cases)).hexdigest()
    if exe is not None:
        require(sha(exe) == meta["binary"], "wrong probe")
        raw, sent = run(exe, cases)
        require(sent == request and sha(exe) == meta["binary"], "changed probe")
        with path.open("xb") as stream:
            stream.write(raw)
    raw = path.read_bytes()
    rows = check(cases, raw)
    return rows, {
        "inputs": request,
        "outputs": hashlib.sha256(raw).hexdigest(),
        "errors": sum(r["error"] is not None for r in rows),
    }


def summarize(calls, records, ids, choices):
    ref = records[CONTROL[-1]]
    output = {}
    for name in ("selected", *LEVELS, CONTROL[0]):
        values = {}
        requested = 0
        failed = []
        for i in ids:
            if name == "selected":
                f = choices[i]["factor"]
                requested += choices[i]["requested_substeps"]
            else:
                f = name
                requested += calls[i][0]["count"] * f
            if (
                f is None
                or records[f][i]["error"] is not None
                or ref[i]["error"] is not None
            ):
                failed.append(calls[i][0]["id"])
                continue
            values[i] = changes(records[f][i], ref[i])
        beyond = [
            calls[i][0]["id"] for i, d in values.items() if max(d.values()) > LIMIT
        ]
        output[str(name)] = {
            "requested_substeps": requested,
            "missing": len(failed),
            "compared": len(values),
            "outside_target": len(beyond),
            "within_target": len(values) - len(beyond),
            "maximum": {
                k: peak({i: r[k] for i, r in values.items()}, calls) for k in KEYS
            },
        }
        if name == "selected":
            output["selected"]["missing_ids"] = failed
            output["selected"]["outside_target_ids"] = beyond
    return {
        "count": len(ids),
        "selections": dict(
            sorted(Counter(str(choices[i]["factor"]) for i in ids).items())
        ),
        "methods": output,
    }


def analyze(inputs, folder, exe=None):
    calls, rows, meta = load(inputs)
    pinned = HERE / "comparison.json"
    require(
        meta == json.loads(pinned.read_bytes())["manifest"], "unrecognized baseline"
    )
    choices = decide(calls, rows)
    decision = folder / "selection.json"
    if exe is not None:
        require(sha(exe) == meta["binary"], "wrong probe")
        folder.mkdir()
        save(decision, choices)
    require(choices == json.loads(decision.read_bytes()), "different partition choices")
    references = {}
    for factor in CONTROL:
        if exe is not None:
            require(not (folder / "stop").exists(), "stop before next reference")
        rows[factor], references[str(factor)] = reference(
            folder, exe, meta, calls, factor
        )
    groups = {"all": list(range(len(calls)))}
    for point in (272, 351):
        for failed in (True, False):
            group = f"{point}-" + ("failed" if failed else "succeeded")
            groups[group] = [
                i
                for i, (item, error) in enumerate(calls)
                if item["point"] == point and (error is not None) == failed
            ]
    require(
        sorted(i for k, v in groups.items() if k != "all" for i in v) == groups["all"],
        "unassigned case",
    )
    return {
        "baseline_sha256": sha(pinned),
        "probe_sha256": meta["binary"],
        "selection_sha256": sha(decision),
        "limit": LIMIT,
        "references": references,
        "denominator_factor": CONTROL[-1],
        "groups": {
            k: summarize(calls, rows, ids, choices) for k, ids in groups.items()
        },
    }


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("batch", type=Path)
    cli.add_argument("folder", type=Path)
    cli.add_argument("report", type=Path)
    cmd = cli.add_mutually_exclusive_group()
    cmd.add_argument(
        "--run", type=Path, help="original P9 probe, fresh output folder required"
    )
    cmd.add_argument("--check", action="store_true")
    args = cli.parse_args()
    result = analyze(args.batch, args.folder, args.run)
    if args.check:
        require(result == json.loads(args.report.read_bytes()), "changed audit")
    else:
        save(args.report, result)
    for k, g in result["groups"].items():
        print(k, g["selections"], g["methods"]["selected"]["within_target"])
