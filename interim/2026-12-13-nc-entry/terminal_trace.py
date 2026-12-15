"""Check P20's compensated first directions against two ordinary-LU local stops."""

import argparse
import json
import math
from pathlib import Path

import numpy as np
from audit import RAW, observe, verify_batch
from entry import HERE, encode, normalize, records, require, sha
from terminal_parents import ERROR, TRIALS, identify, references, report, terminal

PARENTS = HERE / "evidence/terminal-parents.json"


def local_inputs():
    data = json.loads(PARENTS.read_bytes())
    ledger = records()
    require(identify(ledger) == data["inventory"], "wrong inventory")
    rows = []
    for t, r in zip(TRIALS, data["results"], strict=True):
        start, end = ledger[t]
        parent = terminal(t, start)
        row = r["entry_351"]
        q = row["request"]
        state, exponent = normalize(parent["active_material_states"][351])
        require(
            r["trial"] == row["trial"] == t
            and r["stderr"] == end["reason"]
            and q["point"] == 351
            and q["count"] == 1
            and r["parent"] == row["parent_sha256"] == start["parent_hash"]
            and row["width_m"] == start["width_m"]
            and row["parent_state"] == parent["active_material_states"][351]
            and q["state"] == state
            and row["physical_stress_exponent"] == exponent
            and q["id"] == f"p20/{start['path']}/{t}/351/{start['parent_hash']}"
            and sha(encode(q)) == row["input_sha256"],
            "wrong archived point",
        )
        rows.append(row)
    return rows


def residual(item, x):
    """Independent first-substep MCC equations, in units of the parent's pc."""
    p, old = item["law"], item["state"]
    stress = old["effective_stress_compression_positive_kpa"]
    s0 = np.array(stress) / old["preconsolidation_pressure_kpa"]
    de = np.asarray(item["strain"])
    x = np.asarray(x)
    sm = (s0 + x[:6]) / 2
    pm = sum(sm[:3]) / 3
    m2 = p["critical_state_m"] ** 2
    normal = 6 * sm
    normal[:3] = 3 * (sm[:3] - pm) + (2 * pm - math.exp(x[6] / 2)) * m2 / 3
    volume = (1 + old["void_ratio"]) * math.exp(-sum(de[:3]) / 2)
    bulk = volume * pm / p["kappa"]
    shear = bulk * 1.5 * (1 - 2 * p["poisson"]) / (1 + p["poisson"])
    flow = normal * x[7]
    elastic = de - flow
    ev = sum(elastic[:3])
    r = np.empty(8)
    r[:6] = x[:6] - s0
    r[:3] -= bulk * ev + 2 * shear * (elastic[:3] - ev / 3)
    r[3:6] -= shear * elastic[3:]
    r[6] = x[6] - volume * sum(flow[:3]) / (p["lambda"] - p["kappa"])
    pc = math.exp(x[6])
    pressure = sum(x[:3]) / 3
    q2 = 1.5 * sum((x[:3] - pressure) ** 2) + 3 * sum(x[3:6] ** 2)
    r[7] = (q2 / m2 + pressure * (pressure - pc)) / pc**2
    return r


def compare(old, events):
    item = events[0]["input"]
    require(
        len(events) == 36
        and len(old) == 34
        and old[0] == {"evaluation": 351, "count": 1, "strain": item["strain"]}
        and old[1] == {"count": 1, "substep": 0, "tangent": True}
        and events[3]["event"] == "system"
        and events[4]["event"] == "direction"
        and events[-1]["event"] == "end"
        and events[-1]["error"] == ERROR,
        "wrong call or failure",
    )
    before = old[3]
    system, direction = events[3:5]
    errors = {}

    def match(name, ref, value):
        a, b = np.asarray(ref), np.asarray(value)
        require(
            a.shape == b.shape and np.isfinite(a).all() and np.isfinite(b).all(),
            "shape or finite check",
        )
        diff = abs(b - a)
        require(np.all(diff <= 1e-14 + 5e-9 * abs(a)), "different " + name)
        summary = errors.setdefault(name, {"components": 0, "max_absolute": 0.0})
        summary["components"] += int(diff.size)
        summary["max_absolute"] = max(summary["max_absolute"], float(diff.max()))

    require(
        before["iteration"] == system["iteration"] == direction["iteration"] == 0
        and before["x"][7] == system["x"][7] == 0
        and direction["correction"][7] < 0
        and before["dx"][7] < 0,
        "not a negative initial direction",
    )
    match("variables", before["x"], system["x"])
    match("residual", before["r"], system["residual"])
    match("independent_residual", before["r"], residual(item, system["x"]))
    match(
        "jacobian",
        before["jac_rows"],
        np.reshape(system["jacobian_column_major"], (8, 8), order="F"),
    )
    match("direction", before["dx"], direction["correction"])
    positives = smaller = 0
    for i, (ref, candidate) in enumerate(zip(old[4:], events[5:-1], strict=True)):
        point = candidate["x"]
        require(
            candidate["event"] == "candidate"
            and candidate["iteration"] == 0
            and candidate["attempt"] == i
            and candidate["alpha"] == ref["alpha"] == 2.0 ** (-i)
            and ref["finite"] is True
            and candidate["accepted"] is False
            and candidate["residual_norm"] is None
            and point[7] < 0
            and ref["multiplier"] < 0,
            "wrong candidate or observer evaluated an inadmissible step",
        )
        pressure = sum(point[:3]) / 3
        norm = float(np.linalg.norm(residual(item, point)))
        match("multiplier", ref["multiplier"], point[-1])
        match("log_pc", ref["log_pc"], point[-2])
        match("pressure", ref["pressure"], pressure)
        match("independent_candidate_norm", ref["candidate_norm"], norm)
        positives += int(pressure > 0)
        smaller += int(norm < system["residual_norm"])
    return {
        "initial_multiplier_direction": direction["correction"][7],
        "negative_candidates": len(old) - 4,
        "positive_pressure": positives,
        "observer_candidate_norms": 0,
        "independent_norm_decreases": smaller,
        "comparisons": errors,
    }


def verify_trace(folder, rows):
    files = {k: (folder / k).read_bytes() for k in RAW}
    require(
        files["entry.jsonl"] == b"".join(encode(row) + b"\n" for row in rows)
        and files["requests.jsonl"]
        == b"".join(encode(row["request"]) + b"\n" for row in rows),
        "wrong trace inputs",
    )
    raw = files["trace.jsonl"].splitlines(keepends=True)
    events = list(map(json.loads, raw))
    pairs = [(r["request"], ERROR) for r in rows]
    summary = verify_batch(iter(events), pairs, len(TRIALS), sha(files["entry.jsonl"]))
    ends = b"".join(
        line for line, e in zip(raw, events, strict=True) if e["event"] == "end"
    )
    require(
        ends == files["control.jsonl"] and not summary["outcome_mismatches"],
        "wrong trace ending",
    )
    refs = references()
    groups = {
        str(t): compare(refs[t], events[36 * i : 36 * (i + 1)])
        for i, t in enumerate(TRIALS)
    }
    return {
        "global_trials_added": 0,
        "files": {k: sha(v) for k, v in files.items()},
        "trace": summary,
        "groups": groups,
    }


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("folder", type=Path)
    cli.add_argument("summary", type=Path)
    args = cli.add_mutually_exclusive_group()
    args.add_argument("--run", nargs=2, type=Path, metavar=("TRACE", "BASELINE"))
    args.add_argument("--check", action="store_true")
    a = cli.parse_args()
    rows = local_inputs()
    if a.run:
        require(not a.summary.exists(), "new summary required")
        observe(rows, a.folder, *a.run)
    result = verify_trace(a.folder, rows)
    report(a.summary, result, a.check)
    print(json.dumps(result["groups"], indent=2))
