"""Apply two frozen partition choices only to the P20 material batch. No assembly."""

import argparse
import gzip
import json
import subprocess
from pathlib import Path

from build_batch import BINARY
from entry import HERE, geometry, records, require, sha
from first_batch import check_output
from parent_archive import publish
from terminal_parents import TRIALS, entries, identify, new_directory, report
from terminal_partitions import (
    CONTROL,
    COUNT,
    LEVELS,
    LIMIT,
    changes,
    compare,
    native,
    score,
    solve_level,
    summary,
)

MODES = ("stops", "all")
PARENTS = HERE / "evidence/terminal-parents.json"
PARTITIONS = HERE / "evidence/terminal-partitions.json"


def choose_counts(mode, rows):
    require(
        mode in MODES and [r["point"] for r in rows] == list(range(COUNT)),
        "wrong mode or order",
    )
    factors = []
    for row in rows:
        f = 1 if mode == "stops" and row["original_error"] is None else row["factor"]
        require(
            type(f) is int and f in LEVELS and f not in row["failed_factors"],
            "no usable local refinement",
        )
        factors.append(f)
    return factors


def pack(geom, rows, parent, factors, original):
    items = [r["request"] for r in rows]
    require(
        len(items) == len(factors) == COUNT
        and all(i["point"] == j for j, i in enumerate(items)),
        "incomplete material batch",
    )
    materials = list(geom["laws"])
    batch = [
        list(geom["laws"].values()),
        [materials.index(r["material"]) for r in rows],
        parent["active_material_states"],
        [i["strain"] for i in items],
        [i["count"] for i in items],
    ]
    require(
        sha(json.dumps(batch, allow_nan=False).encode()) == original,
        "unmatched initial batch",
    )
    batch[4] = [n * f for n, f in zip(batch[4], factors, strict=True)]
    return json.dumps(batch, allow_nan=False).encode(), sum(batch[4])


def evaluate(binary, path, raw, check):
    if not check:
        process = subprocess.run([binary], input=raw, capture_output=True, check=False)
        require(
            process.returncode == 0 and process.stderr == b"", "material batch failed"
        )
        publish(path, gzip.compress(process.stdout, mtime=0))
    return gzip.decompress(path.read_bytes())


def lookup(items, folder):
    saved = json.loads(PARTITIONS.read_bytes())
    require(
        saved["limit"] == LIMIT and saved["reference_factor"] == 256,
        "changed comparison",
    )
    levels = {}
    for f in (*LEVELS, *CONTROL):
        levels[f], receipt = solve_level(items, folder, f, None)
        require(receipt == saved["fixed"][str(f)], "different fixed levels")
    selected, receipt = native(items, folder, None)
    require(receipt == saved["native"], "different native selection")
    rows = []
    for i, (item, result) in enumerate(zip(items, selected, strict=True)):
        series = {f: r[i] for f, r in levels.items()}
        row = compare(i, item, result, series)
        require(series[256]["error"] is None, "missing reference")
        rows.append(row)
    return levels, rows, saved["groups"]


def point_rows(rows):
    """Retain the original failure as null, never as a zero discrepancy."""

    def values(d):
        return (
            [d[key] for key in ("stress", "pressure", "tangent")]
            if d is not None
            else None
        )

    return [
        [
            r["initial"],
            r["factor"],
            values(r["initial_vs_256"]),
            values(r["selected_vs_256"]),
        ]
        for r in rows
    ]


def batch_check(inputs, build, levels, folder, output, detail, check):
    ledger = records()
    saved = json.loads(PARENTS.read_bytes())
    require(identify(ledger) == saved["inventory"], "wrong ledger")
    binary = build / BINARY
    digest = saved["batch"]["binary"]
    require(sha(binary.read_bytes()) == digest, "wrong batch executable")
    geom = geometry(inputs)
    sources = list(entries(geom, ledger))
    items = [r["request"] for _, _, rows in sources for r in rows]
    data, table, groups = lookup(items, levels)
    if not check:
        require(
            not detail.exists() and not output.exists(), "new evidence paths required"
        )
        new_directory(folder)
    comparisons = []
    points = {}
    for j, (t, parent, rows) in enumerate(sources):
        require(
            t == TRIALS[j] == saved["results"][j]["trial"], "different parent order"
        )
        original = saved["results"][j]["batch_sha256"]
        offset = j * COUNT
        records_at_parent = table[offset : offset + COUNT]
        require(
            summary(t, records_at_parent, [r["physical_stress_exponent"] for r in rows])
            == groups[j],
            "changed local selection",
        )
        points[str(t)] = point_rows(
            [
                {
                    **r,
                    "initial_vs_256": None
                    if r["original_error"]
                    else changes(data[1][i], data[256][i]),
                }
                for i, r in enumerate(records_at_parent, offset)
            ]
        )
        for mode in MODES:
            if not check and (folder / "stop").exists():
                raise InterruptedError("stop before next batch")
            factors = choose_counts(mode, records_at_parent)
            raw, cost = pack(geom, rows, parent, factors, original)
            result = evaluate(binary, folder / f"{t}-{mode}.json.gz", raw, check)
            expected = [data[f][offset + i] for i, f in enumerate(factors)]
            plastic = check_output(result, rows, expected)
            stats = score(
                [
                    {"point": i, "delta": changes(r, data[256][offset + i])}
                    for i, r in enumerate(expected)
                ],
                "delta",
            )
            require(
                not stats["unavailable"] and stats["compared"] == COUNT,
                "incomplete comparison",
            )
            if mode == "all":
                require(
                    stats == groups[j]["selected_vs_256"], "mismatching point results"
                )
            comparisons.append(
                {
                    "trial": t,
                    "mode": mode,
                    "request": sha(raw),
                    "response": sha(result),
                    "plastic_points": plastic,
                    "changed": sum(f != 1 for f in factors),
                    "final_substeps": cost,
                    "vs_256": stats,
                }
            )
            print(t, mode, stats["within"], stats["peak"], flush=True)
    require(sha(binary.read_bytes()) == digest, "batch executable changed")
    payload = (
        json.dumps(points, allow_nan=False, separators=(",", ":")) + "\n"
    ).encode()
    if not check:
        publish(detail, payload)
    require(detail.read_bytes() == payload, "different point comparison")
    report(
        output,
        {
            "global_trials_added": 0,
            "limit": LIMIT,
            "binary": digest,
            "points_sha256": sha(payload),
            "partitions_sha256": sha(PARTITIONS.read_bytes()),
            "parents_sha256": sha(PARENTS.read_bytes()),
            "runs": comparisons,
        },
        check,
    )


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    for name in ("inputs", "build", "levels", "folder", "output", "detail"):
        cli.add_argument(name, type=Path)
    cli.add_argument("--check", action="store_true")
    a = cli.parse_args()
    batch_check(**vars(a))
