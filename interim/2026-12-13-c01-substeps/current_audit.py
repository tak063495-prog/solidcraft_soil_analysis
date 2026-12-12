"""Audit all updated-solver paths and locate every field's first and peak changes."""

import argparse
from pathlib import Path

import numpy as np
from assess import CATEGORIES, GRID, STAGES, History, measured_paths
from current_root import REVISION, UPDATES
from endpoint_impact import compare_schedule, inventory, schedule
from roots_audit import audit_trace, check_patch
from uniform import HERE, LEVELS, ROUTES, binary, level_dir, read, require, save, sha


def change(a, b, category=False):
    require(
        a.shape == b.shape
        and len(a) > 0
        and np.isfinite(a).all()
        and np.isfinite(b).all(),
        "unmatched history",
    )
    changed = np.flatnonzero(np.any((a != b).reshape(len(a), -1), axis=1))
    result = {
        "changed_components": int(np.count_nonzero(a != b)),
        "first_changed_grid_index": int(changed[0]) if changed.size else None,
    }
    if not category:
        delta = np.asarray(b, dtype=float) - np.asarray(a, dtype=float)
        result["peak_absolute_change"] = float(np.max(np.abs(delta)))
        result["peak_grid_index"] = (
            int(np.argmax(np.max(np.abs(delta).reshape(len(a), -1), axis=1)))
            if changed.size
            else None
        )
    return result


def replay(folder, entry):
    require(entry["complete"], "incomplete path")
    h = History(folder / "fields", "native", GRID, entry["stages"])
    require(
        h.meta == entry["fields"] and h.count == GRID * len(STAGES),
        "changed field history",
    )
    require(
        sha(folder / "trace.jsonl") == entry["trace_sha256"], "changed trial history"
    )
    return h


def compare(old, new, earlier, current):
    require(
        current["input_sha256"] == earlier["input_sha256"]
        and current["source_sha256"] == earlier["source_sha256"],
        "input changed",
    )
    if not current["complete"]:
        return {"complete": False, "stop": current["stop"]}
    left, right = replay(old, earlier), replay(new, current)
    names = left.meta["fields"]
    require(
        len(names) == 22 and names.keys() == right.meta["fields"].keys(), "field set"
    )
    return {
        "complete": True,
        "schedule": compare_schedule(schedule(old), schedule(new)),
        "fields": {
            name: change(
                left.grid(name, GRID), right.grid(name, GRID), name in CATEGORIES
            )
            for name in names
        },
    }


def study(base, work):
    prior = read(HERE / "root.json")
    require(
        sha(base / "refined.json") == sha(HERE / "root.json")
        and sha(binary(base)) == prior["build"]["driver_sha256"],
        "wrong comparator",
    )
    before, after = inventory(base), inventory(work)
    require(
        before.keys() == after.keys()
        and {n for n in before if before[n] != after[n]} == UPDATES,
        "unplanned source delta",
    )
    check_patch(work / "controls", work)
    result = measured_paths(work, refine_local=True)
    build = result["build"]
    require(
        build["previous_sha256"] == sha(HERE / "root.json")
        and build["revision"] == REVISION
        and build["compiled"] == after
        and build["proposal"] == "same_side_closing",
        "wrong experiment",
    )
    for key in ("mesh_sha256", "ground_sha256", "independent_limits"):
        require(result[key] == prior[key], "changed " + key)
    result["local_floor_by_level"] = {str(n): n // 32 for n in LEVELS}
    require(
        result["local_floor_by_level"] == prior["local_floor_by_level"],
        "local refinement",
    )
    deltas = {}
    for route in ROUTES:
        deltas[route] = {}
        for n in LEVELS:
            old, new = [level_dir(p, route, n, True) for p in (base, work)]
            a, b = [r["routes"][route]["levels"][str(n)] for r in (prior, result)]
            b["closing_audit"] = audit_trace(new, b["trace_sha256"])
            deltas[route][str(n)] = compare(old, new, a, b)
    return result, deltas


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("base", type=Path)
    parser.add_argument("work", type=Path)
    args = parser.parse_args()
    result, changes = study(args.base, args.work)
    path = args.work / "refined.json"
    save(path, result)
    save(args.work / "delta.json", {"study_sha256": sha(path), "routes": changes})
    save(args.work / "prior-compiled.json", inventory(args.base))
