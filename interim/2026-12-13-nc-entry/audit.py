"""Exercise pre-material capture on the four genuine starts that have a saved parent."""

import argparse
import gzip
import json
import subprocess
import sys
from pathlib import Path

import numpy as np
from entry import (
    INTERIM,
    P19,
    P20,
    bind,
    capture,
    encode,
    geometry,
    load_parent,
    pinned,
    records,
    require,
    sha,
    target_ids,
)

sys.path.insert(0, str(INTERIM / "2026-12-12-mcc-point-trace"))
from replay import verify_batch

CONTROLS = range(1407, 1411)
RAW = ("entry.jsonl", "requests.jsonl", "control.jsonl", "trace.jsonl")


def controls(geom):
    ledger = records()
    rows = []
    for trial in CONTROLS:
        start, verdict = ledger[trial]
        parent = load_parent(P19 / (start["path"] + "-next.json.gz"))
        require(
            verdict["accepted"] is True and parent["next_width"] == start["width_m"],
            "not an archived first start",
        )
        digest = bind(start, parent)
        for point in (272, 351):
            rows.append(capture(geom, parent, start, verdict, point))
        require(digest == bind(start, parent), "parent changed")
    return rows


def archive():
    rows = {trial: [] for trial in CONTROLS}
    for line in gzip.decompress(pinned(P20 / "point351.jsonl.gz")).splitlines():
        row = json.loads(line)
        if row["total"] > max(CONTROLS):
            break
        rows[row["total"]].append(row["trace"])
    return rows


def compare_351(original, trace):
    request = trace[0]["input"]
    require(
        original[0]
        == {"count": request["count"], "evaluation": 351, "strain": request["strain"]}
        and original[1] == {"count": 1, "substep": 0, "tangent": True},
        "recorded predictor differs",
    )
    # Stop immediately before the first primal-only pass. P20 used a
    # compensated LU at this point. The observer uses the native direction.
    end = next(i for i, o in enumerate(original) if o.get("tangent") is False)
    candidate = [
        r
        for r in trace
        if r["event"] in ("candidate", "direction", "system") and not r.get("converged")
    ]
    errors = {}

    def compare(key, x, y):
        x, y = np.asarray(x), np.asarray(y)
        require(
            x.shape == y.shape and np.isfinite(x).all() and np.isfinite(y).all(),
            "invalid comparison",
        )
        diff = abs(x - y)
        row = errors.setdefault(
            key, {"components": 0, "max_absolute": 0.0, "outside_tolerance": 0}
        )
        row["components"] += int(diff.size)
        row["max_absolute"] = max(row["max_absolute"], float(np.max(diff)))
        row["outside_tolerance"] += int(np.count_nonzero(diff > 1e-14 + 5e-9 * abs(x)))

    cursor = 0
    for old in original[3:end]:
        current = candidate[cursor]
        cursor += 1
        if "iteration" in old:
            direction = candidate[cursor]
            cursor += 1
            require(
                current["event"] == "system"
                and direction["event"] == "direction"
                and current["iteration"] == old["iteration"] == direction["iteration"],
                "different Newton path",
            )
            compare("variables", old["x"], current["x"])
            compare("residual", old["r"], current["residual"])
            compare(
                "jacobian",
                old["jac_rows"],
                np.reshape(current["jacobian_column_major"], (8, 8), order="F"),
            )
            compare("direction", old["dx"], direction["correction"])
        else:
            require(
                current["event"] == "candidate"
                and current["alpha"] == old["alpha"]
                and old["finite"] is True,
                "different candidate order",
            )
            compare("candidate_norm", old["candidate_norm"], current["residual_norm"])
            compare("multiplier", old["multiplier"], current["x"][-1])
            compare("log_pc", old["log_pc"], current["x"][-2])
    require(cursor == len(candidate), "missing candidate")
    return errors


def observe(rows, folder, driver, baseline):
    folder.mkdir(parents=True)
    # Write both complete inputs before either process is started.
    (folder / "entry.jsonl").write_bytes(b"".join(encode(v) + b"\n" for v in rows))
    raw = b"".join(encode(v["request"]) + b"\n" for v in rows)
    (folder / "requests.jsonl").write_bytes(raw)
    with (folder / "control.jsonl").open("xb") as output:
        subprocess.run([baseline], input=raw, stdout=output, check=True)
    subprocess.run(
        [driver, folder / "requests.jsonl", folder / "trace.jsonl"], check=True
    )


def audit(folder, expected):
    raw = {key: (folder / key).read_bytes() for key in RAW}
    require(
        raw["entry.jsonl"] == b"".join(encode(r) + b"\n" for r in expected)
        and len(expected) == 8,
        "different material entry",
    )
    pairs = [(r["request"], None) for r in expected]
    require(
        raw["requests.jsonl"] == b"".join(encode(r) + b"\n" for r, _ in pairs),
        "request mismatch",
    )
    events = list(map(json.loads, raw["trace.jsonl"].splitlines()))
    check = verify_batch(iter(events), pairs, len(expected), sha(raw["entry.jsonl"]))
    ends = b"".join(
        line + b"\n"
        for line in raw["trace.jsonl"].splitlines()
        if json.loads(line)["event"] == "end"
    )
    require(
        ends == raw["control.jsonl"] and not check["outcome_mismatches"],
        "unmodified solver differs",
    )
    refs = archive()
    ranges = [i for i, event in enumerate(events) if event["event"] == "begin"] + [
        len(events) - 1
    ]
    comparisons = {}
    for item, i, j in zip(expected, ranges[:-1], ranges[1:], strict=True):
        t = item["trial"]
        if item["request"]["point"] == 351:
            comparisons[str(t)] = compare_351(refs[t], events[i:j])
    return {
        "file_sha256": {k: sha(v) for k, v in raw.items()},
        "missing_parent_trials": target_ids(records()),
        "verified_first_trials": list(CONTROLS),
        "material_calls": check,
        "reference_351": comparisons,
        "binary64_strain_matches": len(comparisons) * 6,
        "global_trials_added": 0,
        "stopped_parents_recovered": 0,
    }


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("inputs", type=Path)
    cli.add_argument("folder", type=Path)
    cli.add_argument("--run", nargs=2, type=Path, metavar=("TRACE", "BASELINE"))
    args = cli.parse_args()
    rows = controls(geometry(args.inputs))
    if args.run:
        observe(rows, args.folder, *args.run)
    result = audit(args.folder, rows)
    with (args.folder / "summary.json").open(
        "x", encoding="utf8", newline="\n"
    ) as stream:
        print(json.dumps(result, indent=2, allow_nan=False), file=stream)
