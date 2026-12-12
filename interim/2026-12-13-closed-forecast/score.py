"""Score the trial-start observations against the later equilibrated histories."""

import argparse
import gzip
import hashlib
import json
import math
import re
from collections import Counter
from pathlib import Path

import numpy as np
from paths import BASE, GROUND, MESH, P7, ROUTES, load, make, require, sha, write

SLIP = BASE * BASE * 1e-4
WORK = BASE * BASE * 1e-2


def stable(run):
    """Only the clocks and the producing binary may differ between the two builds."""

    def clean(obj):
        if isinstance(obj, dict):
            return {k: clean(v) for k, v in obj.items() if k != "elapsed_seconds"}
        if isinstance(obj, list):
            return list(map(clean, obj))
        return obj

    value = clean(run)
    del value["provenance"]["solver_binary_sha256"]
    return hashlib.sha256(
        json.dumps(
            value, sort_keys=True, allow_nan=False, separators=(",", ":")
        ).encode()
    ).hexdigest()


def event(value):
    if value is not None:
        t, pt = value
        require(math.isfinite(t) and type(pt) is int and 0 <= pt < 32, "bad event")
    return value


def compact(trial):
    fields = (
        "stage",
        "progress_from",
        "progress_to",
        "accepted",
        "reason",
        "committed_state_unchanged_on_rejection",
        "relative_force_residual",
    )
    row = {k: trial.get(k) for k in fields}
    audit = trial.get("joint_path_error")
    if audit:
        row["audit"] = {
            k: audit.get(k)
            for k in (
                "base_increment",
                "actual_increment",
                "slip_budget_m",
                "dissipation_budget_kpa_m",
                "maximum_slip_error_m",
                "maximum_dissipation_error_kpa_m",
                "slip_errors_m",
                "dissipation_errors_kpa_m",
                "friction_event_target",
                "reject",
                "old_status",
                "fine_status",
            )
        }
    return row


def metrics(record):
    require(
        (record["slip_budget_m"], record["dissipation_budget_kpa_m"]) == (SLIP, WORK),
        "budget changed",
    )
    slip = np.asarray(record["slip_errors_m"], dtype=float)
    work = np.asarray(record["dissipation_errors_kpa_m"], dtype=float)
    require(
        slip.shape == (32, 3)
        and work.shape == (32,)
        and np.isfinite(slip).all()
        and np.isfinite(work).all(),
        "invalid components",
    )
    top = np.max(abs(slip), axis=1)
    ids = np.flatnonzero((top > SLIP) | (abs(work) > WORK)).tolist()
    return slip, work, ids


def score(entries, complete):
    totals = Counter()
    reasons = Counter()
    decisions = []
    discrepancies = []
    maxima = {"slip_budget": 0.0, "work_budget": 0.0, "event_progress": 0.0}
    current = 0.0
    parent = None
    for number, (p, t) in enumerate(entries, 1):
        start, end = p["from"], p["to"]
        require(
            t["stage"] == "probe"
            and t["progress_from"] == start == current
            and start < end <= 1
            and t["progress_to"] == end,
            "inconsistent proposed path",
        )
        require(
            re.fullmatch("[0-9a-f]{64}", p["parent_sha256"]), "invalid parent digest"
        )
        require(parent is None or parent == p["parent_sha256"], "changed retry parent")
        accepted = t["accepted"]
        require(type(accepted) is bool, "missing decision")
        if accepted:
            current = end
            parent = None
            totals["accepted"] += 1
        else:
            require(t["committed_state_unchanged_on_rejection"] is True, "rollback")
            parent = p["parent_sha256"]
            totals["rejected"] += 1
        truth = t.get("audit")
        actual_event = None
        if truth:
            require(
                truth["base_increment"] == BASE
                and truth["actual_increment"] == end - start,
                "changed increments",
            )
            u, w, actual_ids = metrics(truth)
            require(
                truth["maximum_slip_error_m"] == np.max(abs(u))
                and truth["maximum_dissipation_error_kpa_m"] == np.max(abs(w)),
                "wrong maximum",
            )
            actual_event = event(truth.get("friction_event_target"))
            require(
                truth["reject"] == bool(actual_ids or actual_event), "audit decision"
            )
            if truth["reject"]:
                require(not accepted, "accepted failed audit")
            totals["equilibrated"] += 1
            totals["actual_events"] += int(bool(actual_event))
            totals["actual_over_budget"] += int(bool(actual_ids))
        else:
            require(not accepted, "missing audit on acceptance")
            totals["no_audit"] += 1
        forecast = p.get("forecast")
        if forecast is None:
            reason = p["unavailable"]
            require(isinstance(reason, str) and reason, "missing reason")
            reasons[reason] += 1
            totals["abstained"] += 1
            totals["abstained_accepted" if accepted else "abstained_rejected"] += 1
            continue
        require(p["unavailable"] is None, "contradictory forecast")
        totals["forecast"] += 1
        a, b, predicted_ids = metrics(forecast)
        predicted_event = event(forecast.get("friction_event"))
        if predicted_event is not None:
            offset, index = predicted_event
            require(0 < offset <= end - start, "event outside proposal")
            predicted_event = [start + offset, index]
        predict_reject = bool(predicted_ids or predicted_event)
        label = (
            ("false_alarm" if accepted else "hit")
            if predict_reject
            else ("clear" if accepted else "miss")
        )
        totals[label] += 1
        row = {
            "trial": number,
            "start": start,
            "end": end,
            "accepted": accepted,
            "reason": t["reason"],
            "outcome": label,
            "predicted_ids": predicted_ids,
            "predicted_event": predicted_event,
        }
        if truth:
            totals["paired"] += 1
            require("open" not in truth["old_status"], "forecast on an open parent")
            maxima["slip_budget"] = max(
                maxima["slip_budget"], float(np.max(abs(u - a)) / SLIP)
            )
            maxima["work_budget"] = max(
                maxima["work_budget"], float(np.max(abs(w - b)) / WORK)
            )
            same_event = (actual_event is None) == (predicted_event is None)
            if predicted_event and actual_event:
                same_event = actual_event[1] == predicted_event[1]
                if same_event:
                    totals["matching_events"] += 1
                    maxima["event_progress"] = max(
                        maxima["event_progress"],
                        abs(actual_event[0] - predicted_event[0]),
                    )
            totals["same_point_set"] += int(actual_ids == predicted_ids)
            totals["same_event_index_or_absent"] += int(same_event)
            row.update(
                actual_ids=actual_ids,
                actual_event=actual_event,
                slip_ratio=[float(np.max(abs(v)) / SLIP) for v in (a, u)],
                work_ratio=[float(np.max(abs(v)) / WORK) for v in (b, w)],
            )
            if actual_ids != predicted_ids or not same_event:
                discrepancies.append(row)
        if predict_reject or not accepted:
            decisions.append(row)
    require(bool(entries) and complete == (current == 1.0), "incomplete final coverage")
    return {
        "attempts": len(entries),
        "last_accepted": current,
        "counts": dict(totals),
        "unavailable": dict(reasons),
        "max_differences": maxima,
        "nontrivial_decisions": decisions,
        "point_disagreements": discrepancies,
    }


def capture(work, observer, solver, name, out):
    path = work / name
    manifest = load(work / "manifest.json")
    require(
        sha(MESH) == manifest["mesh"]
        and sha(GROUND) == manifest["ground"]
        and sha(P7) == manifest["source"],
        "changed source",
    )
    require(
        all(sha(path / k) == h for k, h in manifest["files"][name].items()),
        "case digest",
    )
    require(load(path / "case.json") == make(name)[0], "case changed")
    source = path / "run" / "stage-results.json"
    control = path / "control.json"
    data = load(source)
    base = load(control)
    require(
        data["provenance"]["solver_binary_sha256"] == sha(observer), "observer binary"
    )
    require(base["provenance"]["solver_binary_sha256"] == sha(solver), "control binary")
    digest = stable(data)
    control_digest = stable(base)
    require(control_digest == digest, "observer changed the trajectory")
    frames = []
    for frame in data["frames"]:
        state = frame["state"]
        states = [p["status"] for p in state["joints"]["points"]]
        maximum = max(p["equivalent_plastic_strain"] for p in state["material_states"])
        require(
            len(states) == 32 and maximum == 0, "unexpected contact layout or yielding"
        )
        frames.append(
            {
                "name": frame["name"],
                "contact": dict(Counter(states)),
                "maximum_equivalent_plastic_strain": maximum,
                "relative_force_residual": frame["relative_force_residual"],
            }
        )
    clock = [t for t in data["attempts"] if t["stage"] == "probe"]
    prime = [t for t in data["attempts"] if t["stage"] == "prime"]
    require(
        data["attempts"] == prime + clock and len(clock) <= 2065 and len(prime) <= 2065,
        "construction budget",
    )
    point = path / "run" / "forecast.jsonl"
    rows = [
        [json.loads(p), compact(t)]
        for p, t in zip(point.read_bytes().splitlines(), clock, strict=True)
    ]
    records = out / (name + ".jsonl.gz")
    raw = b"".join(
        json.dumps(t, allow_nan=False, separators=(",", ":")).encode() + b"\n"
        for t in rows
    )
    with records.open("xb") as f:
        f.write(gzip.compress(raw, compresslevel=9, mtime=0))
    result = score(rows, data["complete"])
    result.update(
        route=name,
        prime_attempts=len(prime),
        complete=data["complete"],
        failure=data.get("failure_reason"),
        stable_sha256=digest,
        control_stable_sha256=control_digest,
        frames=frames,
        observed_sha256=sha(source),
        control_sha256=sha(control),
        forecast_sha256=sha(point),
        record_sha256=sha(records),
    )
    print(
        name,
        result["counts"],
        result["unavailable"],
        result["max_differences"],
        flush=True,
    )
    return result


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("work", type=Path)
    parser.add_argument("observer", type=Path)
    parser.add_argument("solver", type=Path)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    args.output.mkdir(parents=True, exist_ok=False)
    report = {
        n: capture(args.work, args.observer, args.solver, n, args.output)
        for n in ROUTES
    }
    write(
        args.output / "summary.json",
        {
            "observer": sha(args.observer),
            "solver": sha(args.solver),
            "inputs": load(args.work / "manifest.json"),
            "routes": report,
        },
    )
