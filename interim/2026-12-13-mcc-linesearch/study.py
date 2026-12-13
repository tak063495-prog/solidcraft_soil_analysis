"""Audit all material calls and compare endpoint sensitivity with the finest run."""

import argparse
import hashlib
import json
from collections import Counter
from pathlib import Path

import numpy as np
from batch import (
    LEVELS,
    ORDER,
    PC,
    PINNED,
    STRESS,
    check,
    encode,
    inputs,
    require,
    save,
    scaled,
    sha,
    validate,
)


def payload(cases):
    return "".join(encode(c) + "\n" for c in cases).encode()


def load(folder):
    calls = inputs()
    meta = json.loads((folder / "manifest.json").read_bytes())
    require(set(meta["levels"]) == set(map(str, LEVELS)), "incomplete series")
    results = {}
    for f in LEVELS:
        path = folder / f"level-{f}.jsonl"
        cases = scaled(calls, f)
        raw = path.read_bytes()
        rows = check(cases, raw)
        digest = hashlib.sha256(raw).hexdigest()
        require(
            meta["levels"][str(f)]
            == {
                "inputs": hashlib.sha256(payload(cases)).hexdigest(),
                "outputs": digest,
                "errors": sum(r["error"] is not None for r in rows),
            },
            "changed level",
        )
        if f == 1:
            require(
                digest == PINNED
                and [e for _, e in calls] == [r["error"] for r in rows],
                "baseline mismatch",
            )
        results[f] = rows
    return calls, results, meta


def relative(row, ref, key):
    def get(r):
        return np.atleast_1d(r[ORDER] if key == ORDER else r["update"]["state"][key])

    value, base = get(row), get(ref)
    norm = np.linalg.norm(base)
    require(norm > 0 and np.isfinite(norm), "undefined relative error")
    return float(np.linalg.norm(value - base) / norm)


def peak(values, calls):
    if not values:
        return None
    i = max(values, key=values.get)
    return {"value": values[i], "id": calls[i][0]["id"], "point": calls[i][0]["point"]}


def compare(calls, results, indices, factors):
    stats = {}
    all_ok = set(indices)
    for f in factors:
        ok = {}
        errors = {}
        for i in indices:
            item = calls[i][0]
            row = results[f][i]
            valid = validate(dict(item, count=item["count"] * f), row)
            if valid is None:
                errors[item["id"]] = row["error"]
            else:
                ok[i] = valid
        all_ok.intersection_update(ok)
        stats[str(f)] = {
            "successful_by_point": dict(Counter(str(calls[i][0]["point"]) for i in ok)),
            "failed": errors,
            "max_yield": peak({i: y["yield"] for i, y in ok.items()}, calls),
            "max_volume_error": peak(
                {i: y["volume_error"] for i, y in ok.items()}, calls
            ),
        }
    # Keep the sample common across all factors. The reference is finite.
    common = sorted(all_ok)
    decay = {}
    for field, key in (("stress", STRESS), ("pc", PC), ("tangent", ORDER)):
        previous = {}
        decreasing = set(common)
        for f in factors[:-1]:
            differences = {
                i: relative(results[f][i], results[factors[-1]][i], key) for i in common
            }
            if previous:
                decreasing = {i for i in decreasing if differences[i] < previous[i]}
            stats[str(f)][field] = peak(differences, calls)
            previous = differences
        decay[field] = len(decreasing)
    return {
        "inputs_by_point": dict(Counter(str(calls[i][0]["point"]) for i in indices)),
        "complete": len(common),
        "strict_decrease": decay,
        "levels": stats,
    }


def study(folder):
    calls, results, meta = load(folder)
    groups = {}
    for stopped, name in [
        (True, "originally_stopped"),
        (False, "originally_completed"),
    ]:
        indices = [
            i for i, (_, error) in enumerate(calls) if (error is not None) == stopped
        ]
        groups[name] = compare(calls, results, indices, LEVELS[int(stopped) :])
    return {
        "manifest": meta,
        "manifest_sha256": sha(folder / "manifest.json"),
        "reference": LEVELS[-1],
        **groups,
    }


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("folder", type=Path)
    p.add_argument("output", type=Path)
    a = p.parse_args()
    save(a.output, study(a.folder))
