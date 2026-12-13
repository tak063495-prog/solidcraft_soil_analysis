"""Compare the two production runs with all solver and accuracy controls fixed."""

import argparse
import gzip
import json
from pathlib import Path

from compare import canonical, events, load, require
from experiment import HERE
from retain import NEXT_DIGEST
from retain_audit import check_settings, normalized, summarize
from retain_current import MODES, check
from retain_curve import archived
from retain_next import END, START
from span_fields import compare_states, state

RESET = "material_repartition_reset"
RETAIN = "material_repartition_retain"


def attempt(log, mode, source):
    head, *body, final = log
    settings = source["settings"].copy()
    if mode == "retain":
        settings["geostatic_retain_iterate"] = True
    require(head == {**source, "settings": settings}, "different input or build")
    rows, end = summarize(body, START)
    accepted = sum(r["verdict"] == "ok" for r in rows)
    require(
        final["kind"] == "outcome"
        and final["accepted"] == accepted == 1
        and final["attempts"] == len(rows)
        and final["progress"] == end
        and final["reason"] == "checkpoint_requested"
        and rows[-1]["verdict"] == "ok"
        and rows[-1]["force"] <= settings["relative_force_tolerance"]
        and all(r["linear_max"] <= settings["relative_linear_tolerance"] for r in rows)
        and all(
            r["target"] == START + (END - START) / 2**i for i, r in enumerate(rows)
        ),
        "wrong attempt or termination",
    )
    reasons = [e["reason"] for e in body if e["kind"] == "newton" and e["reason"]]
    allowed = {RESET, RETAIN} if mode == "retain" else {RESET}
    require(set(reasons) <= allowed, "wrong repartition treatment")
    return {
        "trials": rows,
        "resets": reasons.count(RESET),
        "retained": reasons.count(RETAIN),
        "progress": end,
        "direct": end == END,
    }


def compare(logs, binary):
    previous = archived(HERE / "retain-next-evidence/candidate.jsonl.gz")
    source = {**previous[0], "binary": binary}
    require(source["result"] == NEXT_DIGEST, "wrong parent")
    check_settings(source["settings"])
    result = {m: attempt(logs[m], m, source) for m in MODES}
    control, trial = (logs[m][1:-1] for m in ("control", "retain"))
    first = next((i for i, e in enumerate(trial) if e["reason"] == RETAIN), len(trial))
    require(
        list(map(normalized, control[:first])) == list(map(normalized, trial[:first]))
        and (
            (first == len(trial) == len(control))
            or (
                first < min(len(control), len(trial))
                and control[first]["reason"] == RESET
                and control[first]["newton_iteration"]
                == trial[first]["newton_iteration"]
                and control[first]["progress"] == trial[first]["progress"]
            )
        ),
        "different path before first retained displacement",
    )
    result["identical_prefix_events"] = first
    result["matched"] = result["control"]["progress"] == result["retain"]["progress"]
    result["same_state_as_previous_experiment"] = (
        logs["retain"][-1]["state"] == previous[-1]["state"]
    )
    return result


def audit(work, output, verify):
    meta = check(work)
    require(load(work / "build.json") == meta, "changed build")
    logs = {m: events(work / f"{m}.jsonl") for m in MODES}
    summary = compare(logs, meta["binary"])
    data = {
        m: state(
            work / f"{m}-fields.json", logs[m][-1]["state"], end=summary[m]["progress"]
        )
        for m in MODES
    }
    if summary["matched"]:
        fields = compare_states(data["control"], data["retain"])
        for name in (
            "applied_nodal_load_kn",
            "excavation_release_load_kn",
            "geostatic_release_load_kn",
        ):
            require(fields["fields"][name]["max_absolute"] == 0, "loads differ")
        summary["fields"] = fields
    if not verify:
        output.mkdir()
    for name, items in logs.items():
        payload = b"".join(canonical(item) + b"\n" for item in items)
        path = output / f"{name}.jsonl.gz"
        if verify:
            require(gzip.decompress(path.read_bytes()) == payload, "different events")
        else:
            path.write_bytes(gzip.compress(payload, mtime=0))
    for name, record in (("build", meta), ("summary", summary)):
        path = output / f"{name}.json"
        payload = (json.dumps(record, allow_nan=False, indent=2) + "\n").encode()
        if verify:
            require(path.read_bytes() == payload, "different " + name)
        else:
            path.write_bytes(payload)
    print({k: v for k, v in summary.items() if k != "fields"})


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("work", type=Path)
    cli.add_argument("output", type=Path)
    cli.add_argument("--check", action="store_true")
    args = cli.parse_args()
    audit(args.work, args.output, args.check)
