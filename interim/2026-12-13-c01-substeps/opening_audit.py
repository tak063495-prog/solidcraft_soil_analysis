"""Measure the opening transient and the repeated tail without changing the gate."""

import argparse
import json
import math
from pathlib import Path

import numpy as np
from assess import CATEGORIES, GRID, STAGES, audit_case, observed, score
from current_audit import change, replay
from opening import changed, checked, location
from roots_audit import audit_trace
from transfer import folder, transfer_case
from uniform import HERE, LEVELS, original, read, require, save, sha

SLIPS = ("plastic_slip", "accumulated")
OPEN = STAGES.index("open")
START = OPEN * GRID
END = START + GRID


def transitions(path, history):
    """Match the coarse grid with every accepted open-mask change."""
    parent = 0
    moves = []
    progress = []
    for event in map(json.loads, (path / "trace.jsonl").read_bytes().splitlines()):
        if event["stage"] != "open" or not event["accepted"]:
            continue
        a, b, c = event["path"]["masks"]
        require(a == parent and a | b == b and b | c == c, "nonmonotone opening")
        if a != c:
            moves.append(
                {
                    "from": event["from"],
                    "to": event["to"],
                    "opened": [j for j in range(32) if (c ^ a) >> j & 1],
                }
            )
        parent = c
        if (event["to"] * GRID).is_integer():
            progress.append(c)
    status = history.grid("contact_status", GRID)[START:END]
    require(status.shape == (GRID, 32) and len(progress) == GRID, "incomplete opening")
    for row, mask in zip(status, progress, strict=True):
        require(
            sum(1 << i for i, v in enumerate(row) if v == 0) == mask,
            "wrong open points",
        )
    require(
        parent == 2**32 - 1 and sum(len(m["opened"]) for m in moves) == 32,
        "missing opening",
    )
    return {"first_fully_open": progress.index(parent) + 1, "events": moves}


def contribution(values, first):
    """Indices include the accepted parent at zero, but the stage metric does not."""
    require(1 <= first <= GRID and len(values) == 3, "invalid split")
    for x in values:
        require(
            len(x) == GRID + 1 and x.shape[1] == 32 and np.isfinite(x).all(),
            "invalid series",
        )
        require(np.all(x[first:] == x[first]), "slip changed after full opening")
    parts = {}
    for label, s in (
        ("full", slice(1, None)),
        ("transient", slice(1, first)),
        ("one_tail_value", slice(1, first + 1)),
    ):
        parts[label] = observed(*(v[s] for v in values))
    pairs = {}
    for key, u, v in zip(("coarse", "fine"), values[:-1], values[1:], strict=True):
        delta = (u - v).reshape(GRID + 1, 32, -1)
        energy = np.sum(delta**2, axis=(1, 2))
        transient = float(energy[1:first].sum())
        tail = float(energy[first]) * (GRID + 1 - first)
        total = parts["full"][key + "_norm"] ** 2
        require(
            math.isclose(transient + tail, total, rel_tol=1e-12), "norm decomposition"
        )
        end = delta[-1]
        by_point = np.sum(end**2, axis=1)
        pairs[key] = {
            "parent_norm_m": float(np.sqrt(energy[0])),
            "last_norm_m": float(np.sqrt(energy[-1])),
            "tail_energy_share": tail / total if total else None,
            "largest_point": int(by_point.argmax()) if energy[-1] else None,
            "largest_point_share": float(by_point.max() / energy[-1])
            if energy[-1]
            else None,
        }
    return {"metrics": parts, "pairs": pairs}


def decompose(histories, paths, report):
    changes = {
        str(n): transitions(p, h)
        for n, p, h in zip(LEVELS, paths, histories, strict=True)
    }
    first = max(d["first_fully_open"] for d in changes.values())
    fields = {}
    for k in SLIPS:
        result = contribution(
            [h.grid(k, GRID)[START - 1 : END] for h in histories], first
        )
        metric = report["fields"][k]["by_stage"]["open"]
        for name, x in result["metrics"]["full"].items():
            y = metric[name]
            require(
                math.isclose(x, y, rel_tol=1e-12) if isinstance(x, float) else x == y,
                "different archived metric",
            )
        fields[k] = result
    return {
        "levels": changes,
        "common_first_open": first,
        "repeated_count": GRID + 1 - first,
        "fields": fields,
    }


def prior(work):
    checked(work)
    base = read(HERE / "transfer.json")
    paths = [folder(work, n) for n in LEVELS]
    histories = []
    for n, p in zip(LEVELS, paths, strict=True):
        row = base["levels"][str(n)]
        require(
            sha(p / "input.json") == row["input_sha256"]
            and read(p / "input.json") == transfer_case(n),
            "wrong control",
        )
        histories.append(replay(p, row))
    return histories, decompose(histories, paths, base)


def measure(work):
    baseline, original_split = prior(work)
    results = {}
    histories = []
    changes = {}
    paths = []
    for n, h in zip(LEVELS, baseline, strict=True):
        p = location(work, n)
        paths.append(p)
        entry, current = audit_case(p, n, changed(n), original("original", n))
        entry["closing_audit"] = audit_trace(p, entry["trace_sha256"])
        results[str(n)] = entry
        histories.append(current)
        count = current.count
        if count:
            changes[str(n)] = {
                k: change(
                    h.grid(k, GRID)[:count], current.grid(k, GRID), k in CATEGORIES
                )
                for k in h.meta["fields"]
            }
    study = score(histories)
    split = (
        decompose(histories, paths, study)
        if study["common_coordinates"] >= END
        else None
    )
    return {
        "control_sha256": sha(HERE / "transfer.json"),
        "minimum_divisor": 4,
        "levels": results,
        "changes": changes,
        "baseline_split": original_split,
        "candidate_split": split,
        **study,
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("work", type=Path)
    parser.add_argument("out", type=Path)
    parser.add_argument("--baseline", action="store_true")
    args = parser.parse_args()
    work = args.work.resolve()
    result = prior(work)[1] if args.baseline else measure(work)
    save(args.out, result)
