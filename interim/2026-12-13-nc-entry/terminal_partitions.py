"""Compare all independent point responses at the two archived rejected widths."""

import argparse
import json
import sys
from collections import Counter
from pathlib import Path

from entry import HERE, INTERIM, geometry, records, require, sha
from parent_archive import publish
from terminal_parents import ERROR, TRIALS, entries, identify, report

sys.path.insert(0, str(INTERIM / "2026-12-13-mcc-linesearch"))
from batch import LEVELS, run
from doubling import CONTROL, LIMIT, changes
from native_partition import verify_selection
from other_points import BINARY, solve_level
from study import payload

COUNT = 1296
NATIVE = "9decd3aea66231f7fbba126fcc2a07fd036a48bfd23595eb6fd12eaa90b69be6"


def requests(inputs):
    ledger = records()
    identify(ledger)
    saved = json.loads((HERE / "evidence/terminal-parents.json").read_bytes())[
        "results"
    ]
    items = []
    powers = []
    for (t, _, rows), base in zip(
        entries(geometry(inputs), ledger), saved, strict=True
    ):
        require(
            base["trial"] == t
            and base["entry_351"] == rows[351]
            and len(rows) == COUNT,
            "different stop",
        )
        for point, row in enumerate(rows):
            item = row["request"]
            require(
                item["point"] == point and row["parent_sha256"] == base["parent"],
                "wrong point",
            )
            items.append(item)
            powers.append(row["physical_stress_exponent"])
    require(len({x["id"] for x in items}) == 2 * COUNT, "lost calls")
    return items, powers


def native(items, folder, exe):
    file = folder / "native.jsonl"
    request = sha(payload(items))
    if exe and not file.exists():
        require(sha(exe.read_bytes()) == NATIVE, "different selection executable")
        raw, sent = run(exe, items)
        require(
            sent == request and sha(exe.read_bytes()) == NATIVE,
            "changed selection or input",
        )
        publish(file, raw)
    raw = file.read_bytes()
    require(raw.endswith(b"\n"), "incomplete selection")
    rows = list(map(json.loads, raw.splitlines()))
    return rows, {"binary": NATIVE, "inputs": request, "outputs": sha(raw)}


def compare(index, item, result, series):
    # The 256x reference is never used to select a level. A failed reference
    # must not silently turn an unverified response into a successful check.
    factor, cost = verify_selection(item, index, result, {f: series[f] for f in LEVELS})
    ref = series[256]
    delta = changes(series[factor], ref) if factor and ref["error"] is None else None
    fine = series[128]
    return {
        "point": item["point"],
        "initial": item["count"],
        "factor": factor,
        "requested": cost,
        "original_error": series[1]["error"],
        "failed_factors": [
            f for f in (*LEVELS, *CONTROL) if series[f]["error"] is not None
        ],
        "selected_vs_256": delta,
        "128_vs_256": changes(fine, ref)
        if not (fine["error"] or ref["error"])
        else None,
    }


def score(rows, key):
    compared = [r for r in rows if r[key] is not None]
    result = {
        "compared": len(compared),
        "within": sum(max(r[key].values()) <= LIMIT for r in compared),
        "outside": [r["point"] for r in compared if max(r[key].values()) > LIMIT],
        "unavailable": [r["point"] for r in rows if r[key] is None],
        "peak": {},
    }
    if compared:
        for metric in compared[0][key]:
            worst = max(compared, key=lambda r: r[key][metric])
            result["peak"][metric] = {
                "value": worst[key][metric],
                "point": worst["point"],
            }
    return result


def summary(t, rows, powers):
    require(
        [r["point"] for r in rows] == list(range(COUNT)) and len(powers) == COUNT,
        "wrong point order or exponent count",
    )
    stopped = [r for r in rows if r["original_error"]]
    require(
        stopped
        and stopped[0]["point"] == 351
        and stopped[0]["original_error"] == ERROR,
        "first rejection not reproduced",
    )
    return {
        "trial": t,
        "count": len(rows),
        "stress_exponent_range": [min(powers), max(powers)],
        "requested_substeps": sum(r["requested"] for r in rows),
        "original_failures": stopped,
        "choices": dict(sorted(Counter(str(r["factor"]) for r in rows).items())),
        "point_272": rows[272],
        **{key: score(rows, key) for key in ("selected_vs_256", "128_vs_256")},
    }


def audit(inputs, folder, output, binaries=None):
    require(
        __debug__
        and LIMIT == 1e-3
        and LEVELS == (1, 2, 4, 8, 16, 32, 64)
        and CONTROL == (128, 256),
        "wrong selection policy",
    )
    fixed = study = None
    if binaries:
        fixed, study = binaries
        require(
            folder.resolve().is_relative_to((INTERIM.parent / "runs").resolve())
            and not output.exists(),
            "new report under runs, or use --check",
        )
        require(
            sha(fixed.read_bytes()) == BINARY and sha(study.read_bytes()) == NATIVE,
            "different solver",
        )
        folder.mkdir(exist_ok=True)
    items, powers = requests(inputs)
    fixed_data = {}
    receipts = {}
    for f in (*LEVELS, *CONTROL):
        fixed_data[f], receipts[str(f)] = solve_level(items, folder, f, fixed)
    if binaries and (folder / "stop").exists():
        raise InterruptedError("stop before native study")
    chosen, stamp = native(items, folder, study)
    results = []
    for i, (item, result) in enumerate(zip(items, chosen, strict=True)):
        series = {f: rows[i] for f, rows in fixed_data.items()}
        results.append(compare(i, item, result, series))
    checks = []
    for j, t in enumerate(TRIALS):
        part = slice(j * COUNT, (j + 1) * COUNT)
        group = summary(t, results[part], powers[part])
        checks.append(group)
        print(t, group["choices"], group["selected_vs_256"], flush=True)
    report(
        output,
        {
            "global_trials_added": 0,
            "reference_factor": 256,
            "limit": LIMIT,
            "fixed": receipts,
            "native": stamp,
            "groups": checks,
        },
        not binaries,
    )


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    for key in ("inputs", "folder", "output"):
        cli.add_argument(key, type=Path)
    flags = cli.add_mutually_exclusive_group(required=True)
    flags.add_argument("--run", nargs=2, type=Path, metavar=("FIXED", "STUDY"))
    flags.add_argument("--check", action="store_true")
    args = cli.parse_args()
    audit(args.inputs, args.folder, args.output, args.run)
