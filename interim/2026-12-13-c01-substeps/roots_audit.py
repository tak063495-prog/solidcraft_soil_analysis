"""Check every observed open-to-closed proposal against the stored gap triplets."""

import argparse
import json
import math
from collections import Counter
from pathlib import Path

from assess import measured_paths
from closing_root import CONTROL, DRIVER, EVENT, PATH, edits, inventory
from uniform import LEVELS, ROUTES, level_dir, read, require, save, sha


def predict(gaps, *, one_sided=True):
    """Reconstruct the proposed position, in units of one complete trial."""
    require(len(gaps) == 3 and all(math.isfinite(v) for v in gaps), "bad gap")
    a, b, c = gaps
    if a > 0 >= b:
        h = 0
        point = 1 - b / (c - b) if c < b else None
    elif b > 0 >= c:
        h = 1
        point = -b / (b - a) if a > b else None
    else:
        raise ValueError("missing closure")
    if one_sided and point is not None and 0 < point < 1:
        return (h + point) * 0.5, "linear"
    lo, hi = 0.0, 1.0
    for _ in range(48):
        s = (lo + hi) * 0.5
        t = s + h
        v = a + t * (b - a) + 0.5 * t * (t - 1) * (a - 2 * b + c)
        if v > 0:
            lo = s
        else:
            hi = s
    return (h + (lo + hi) * 0.5) * 0.5, "quadratic"


def crossings(row, minimum, *, one_sided=True):
    path = row["path"]
    if not path:
        require(not row["accepted"], "missing accepted trial")
        return []
    masks = path["masks"]
    require(all(type(i) is int and 0 <= i < 2**32 for i in masks), "open bit mask")
    a, b, c = masks
    target = (a & ~b) | (b & ~c)
    expected = [i for i in range(32) if (target >> i) & 1]
    require([j for j, _ in path["closing"]] == expected, "unmatched crossing mask")
    start = row["from"]
    width = row["to"] - start
    result = []
    for i, gaps in path["closing"]:
        require(
            [x > 0 for x in gaps] == [bool(m & (1 << i)) for m in masks],
            "inconsistent gap sign",
        )
        alpha, method = predict(gaps, one_sided=one_sided)
        offset = alpha * width
        distance = min(offset, width - offset)
        candidate = distance > minimum
        if candidate:
            event = path["event"]
            require(
                not row["accepted"]
                and row["rolled_back"]
                and path["rejected"]
                and event is not None
                and start < event[0] <= start + offset
                and 0 < path["next"] <= offset,
                "unresolved internal closure",
            )
        if row["accepted"]:
            require(
                not path["rejected"]
                and path["event"] is None
                and not row["rolled_back"],
                "invalid accepted crossing",
            )
        result.append(
            {
                "point": i,
                "method": method,
                "predicted": start + offset,
                "edge_distance": distance,
                "candidate": candidate,
            }
        )
    return result


def audit_trace(folder, expected_hash, *, one_sided=True, narrow=True):
    case = read(folder / "input.json")
    minimum = case["settings"]["minimum_increment"]
    require(0 < minimum < 1, "minimum step")
    refinements = case["settings"].get("boundary_refinements", {})
    by_stage = {
        name: item["minimum_increment"]
        for name, item in refinements.items()
        if "minimum_increment" in item
    }
    require(
        set(by_stage) <= {s["name"] for s in case["stages"]}
        and all(0 < value <= minimum for value in by_stage.values()),
        "invalid boundary minimum",
    )
    guard = minimum
    if not narrow:
        require(not by_stage, "stage minima require narrow reclosure guards")
        base = case["settings"]["initial_increment"]
        require(
            all(s.get("initial_increment", base) == base for s in case["stages"]),
            "non-uniform base for distance audit",
        )
        guard = max(base / 64, minimum)
    raw = folder / "trace.jsonl"
    require(sha(raw) == expected_hash, "trace changed")
    counts = Counter()
    accepted = []
    for j, row in enumerate(map(json.loads, raw.read_bytes().splitlines()), 1):
        threshold = by_stage.get(row["stage"], guard)
        for crossing in crossings(row, threshold, one_sided=one_sided):
            counts[crossing["method"]] += 1
            if crossing["candidate"]:
                counts["interior"] += 1
            if row["accepted"]:
                accepted.append(
                    dict(
                        attempt=j,
                        stage=row["stage"],
                        start=row["from"],
                        end=row["to"],
                        **crossing,
                    )
                )
    report = {"minimum": minimum, "counts": dict(counts), "accepted": accepted}
    if by_stage:
        report["boundary_minima"] = by_stage
    if not narrow:
        report["edge_threshold"] = guard
    return report


def check_patch(base, work):
    previous, current = inventory(base), inventory(work)
    files = {CONTROL, EVENT, PATH, DRIVER}
    require(
        previous.keys() == current.keys()
        and {k for k in previous if previous[k] != current[k]} == files,
        "source set",
    )
    for name in files:
        require(
            (work / name).read_text(encoding="utf8")
            == edits(name, (base / name).read_text(encoding="utf8")),
            "changed patch",
        )


def compare(base, work):
    prior = read(base / "refined.json")
    check_patch(base, work)
    result = measured_paths(work, refine_local=True)
    require(
        result["build"]["refined_sha256"] == sha(base / "refined.json")
        and result["build"]["proposal"] == "same_side_closing",
        "unrelated baseline",
    )
    for key in ("mesh_sha256", "ground_sha256", "independent_limits"):
        require(result[key] == prior[key], "modified " + key)
    for route in ROUTES:
        for n in LEVELS:
            row = result["routes"][route]["levels"][str(n)]
            original = prior["routes"][route]["levels"][str(n)]
            for field in ("input_sha256", "source_sha256"):
                require(row[field] == original[field], "unpaired case")
            row["closing_audit"] = audit_trace(
                level_dir(work, route, n, True), row["trace_sha256"]
            )
    result.update(local_floor_by_level={str(n): n // 32 for n in LEVELS})
    require(
        result["local_floor_by_level"] == prior["local_floor_by_level"],
        "different contact partitions",
    )
    return result


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("base", type=Path)
    parser.add_argument("work", type=Path)
    args = parser.parse_args()
    save(args.work / "refined.json", compare(args.base, args.work))
