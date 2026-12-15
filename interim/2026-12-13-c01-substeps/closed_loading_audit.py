"""Reassemble and compare the closed-loading trials to the original and capped paths."""

import argparse
import math
from pathlib import Path

import numpy as np
from balance import enforce
from closed_audit_pair import decision
from closed_loading import (
    BASE_SHA,
    CAP_SHA,
    HERE,
    LEVELS,
    MODES,
    ORIGINAL,
    build_id,
    parent,
    read,
    receipt,
    require,
    save,
    settings,
)
from closed_proposal import configuration, input_hash
from closed_proposal import receipt as control_receipt
from closed_work_gaps import COUNT, FIELD, GRID, PAIRS, ZONES, partition
from native_opening import receipt as original_receipt
from native_opening import setup
from opening_gate import evaluate, history, stages
from opening_pair import fields, prefix

OUT = HERE / "closed-loading.json"
REFERENCES = ("baseline", "capped")


def inspect_level(folder, n, mode, build):
    if mode == "baseline":
        config = setup(n)[0]
        stamp = original_receipt(folder, n)
    elif mode == "capped":
        config = configuration(n, mode)
        stamp = control_receipt(folder, n, mode, build["driver_sha256"])
    else:
        config = settings(n, mode)
        stamp = receipt(folder, n, mode)
    require(stamp == read(folder / "receipt.json"), "changed receipt")
    row, h = history(folder, config, stamp["dissipation.jsonl"])
    row.update(receipt=stamp, fields=h.meta)
    return row, h


def comparison(old, new, folders):
    a, u = old
    b, v = new
    return {
        **prefix(a, b, folders, split=1),
        **fields(u, v, split=1),
        "extra_attempts": b["attempts"] - a["attempts"],
        "extra_accepted": b["accepted"] - a["accepted"],
    }


def check_partition(parts, runs):
    require(list(parts) == list(PAIRS), "wrong work pairs")
    for pair, scopes in parts.items():
        require(list(scopes) == ["recontact", "common"], "missing scope")
        for scope, entry in scopes.items():
            expected = list(ZONES)
            if scope == "recontact":
                expected = expected[: expected.index("reverse")]
            require(
                list(entry["parts"]) == expected
                and list(map(sum, zip(*entry["parts"].values(), strict=True)))
                == entry["levels"]
                and len(entry["levels"]) == 2
                and sum(entry["levels"]) == entry["total"],
                "unbalanced work sources",
            )
            for name, run in zip(("before", "after"), runs, strict=True):
                r = run["fields"][FIELD]
                row = r["common"] if scope == "common" else r["by_stage"][scope]
                require(
                    math.isclose(row[pair + "_norm"], entry[name], rel_tol=1e-12),
                    "wrong work norm",
                )
            a, b = entry["before"], entry["after"]
            delta = entry["total"] / 2 ** entry["denominator_power"]
            require(
                abs(delta - (b * b - a * a)) <= 1e-12 * (a * a + b * b),
                "wrong work total",
            )


def verify_level(row):
    """Reconcile stage counts and mechanics maxima with the per-stage checks."""
    counters = stages({**row, "seed_queries": 0, "arc_reviews": 0})
    require(all(row[k] == v for k, v in counters.items()), "changed stage counters")
    audit = row["reassembly"]
    checks = audit["stages"]
    maxima = audit["maxima"]
    enforce(maxima)
    count = row["fields"]["count"]
    require(
        len(row["fields"]["fields"]) == 22
        and count == audit["measured"]
        and (not row["complete"] or count == COUNT)
        and len(checks) == (count + GRID - 1) // GRID,
        "incomplete balance",
    )
    for j, check in enumerate(checks):
        require(
            check["stage_index"] == j
            and check["points"] == min(GRID, count - j * GRID),
            "different reassembly samples",
        )
        enforce({k: check[k] for k in maxima})
    require(
        all(v == max(check[k] for check in checks) for k, v in maxima.items()),
        "wrong mechanics maxima",
    )


def validate(report):
    """Check the archived verdicts without access to working solver outputs."""
    control = parent()
    runs = (read(ORIGINAL), control["capped"])
    require(
        report["sources"] == [BASE_SHA, CAP_SHA]
        and report["build"] == control["build"]
        and list(report["cases"]) == list(MODES),
        "wrong closed-loading study",
    )
    for mode, case in report["cases"].items():
        trial = case["trial"]
        require(list(case["paired"]) == list(map(str, LEVELS)), "missing level")
        for n in LEVELS:
            key = str(n)
            row = trial["levels"][key]
            stamp = row["receipt"]
            require(
                stamp["level"] == n
                and stamp["driver_sha256"] == control["build"]["driver_sha256"]
                and stamp["input.json"] == input_hash(settings(n, mode)),
                "wrong archived input",
            )
            verify_level(row)
            for name, ref in zip(REFERENCES, runs, strict=True):
                before = ref["levels"][key]
                match = case["paired"][key][name]
                require(
                    row["stages"][0] == before["stages"][0]
                    and match["common_prefix"] == GRID
                    and match["accepted"] == row["stages"][0]["accepted"]
                    and match["extra_attempts"] == row["attempts"] - before["attempts"]
                    and match["extra_accepted"] == row["accepted"] - before["accepted"],
                    "different geostatic state or counts",
                )
            require(
                len({v["work_sha256"] for v in case["paired"][key].values()}) == 1,
                "different initial work",
            )
        gate = decision(runs[0], trial)
        require(case["gate"] == gate, "wrong acceptance gate")
        if gate["comparison"] is None:
            require("work" not in case, "incomplete comparison")
        else:
            check_partition(case["work"], (runs[0], trial))


def measure(original, capped, root, driver, levels=LEVELS, *, source_root=None):
    source = parent()
    build = source["build"]
    folders = {
        "baseline": original,
        "capped": capped,
        **{mode: root / mode for mode in MODES},
    }
    require(
        build_id(driver, source_root=source_root) == build
        and all(read(folders[k] / "build.json") == build for k in ("capped", *MODES)),
        "changed solver",
    )
    refs = {"baseline": read(ORIGINAL), "capped": source["capped"]}
    records = {name: {} for name in folders}
    series = {name: [] for name in folders}
    cases = {mode: {"paired": {}} for mode in MODES}
    for n in levels:
        key = str(n)
        if (root / "stop").exists():
            raise InterruptedError("stop before next level")
        loaded = {}
        for name, folder in folders.items():
            row, h = inspect_level(folder / key, n, name, build)
            if name in refs:
                saved = refs[name]["levels"][key]
                require(
                    all(value == saved[k] for k, value in row.items()),
                    "different original data",
                )
                row = saved
            records[name][key] = row
            series[name].append(h)
            loaded[name] = (row, h)
        for mode in MODES:
            cases[mode]["paired"][key] = {
                ref: comparison(
                    loaded[ref], loaded[mode], [folders[ref] / key, folders[mode] / key]
                )
                for ref in refs
            }
    require(
        build_id(driver, source_root=source_root) == build,
        "build changed during analysis",
    )
    report = {"sources": [BASE_SHA, CAP_SHA], "build": build, "cases": cases}
    full = tuple(levels) == LEVELS
    require(full or len(levels) == 1, "need a triplet or a single level")
    if full:
        for ref, archived in refs.items():
            require(
                evaluate(records[ref], series[ref]) == archived,
                "different original score",
            )
    for mode, case in cases.items():
        trial = evaluate(records[mode], series[mode])
        case["trial"] = trial
        if not full:
            require(
                "verdict" not in trial and trial["passed"] is not True,
                "premature verdict",
            )
            continue
        gate = decision(refs["baseline"], trial)
        case["gate"] = gate
        if gate["comparison"] is not None:
            values = np.stack(
                [[h.grid(FIELD, GRID) for h in series[k]] for k in ("baseline", mode)]
            )
            case["work"] = partition(values, (refs["baseline"], trial))
    if full:
        validate(report)
    return report


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("original", "capped", "root", "driver"):
        parser.add_argument(name, type=Path)
    parser.add_argument("--level", type=int, choices=LEVELS)
    parser.add_argument("--output", type=Path, default=OUT)
    parser.add_argument("--check", action="store_true")
    parser.add_argument(
        "--source-root", type=Path, help="archived source for --check only"
    )
    args = parser.parse_args()
    if args.source_root and not args.check:
        parser.error("--source-root requires --check")
    if args.level and args.output.resolve() == OUT.resolve():
        parser.error("single levels require a separate output path")
    report = measure(
        args.original,
        args.capped,
        args.root,
        args.driver,
        (args.level,) if args.level else LEVELS,
        source_root=args.source_root,
    )
    if args.check:
        require(report == read(args.output), "changed closed-loading report")
    else:
        save(args.output, report)
    for mode, case in report["cases"].items():
        trial = case["trial"]
        for key, row in trial["levels"].items():
            print(
                mode,
                key,
                row["complete"],
                row["attempts"],
                row["accepted"],
                row["reassembly"]["maxima"]["force_residual_ratio"],
                case["paired"][key]["baseline"]["first_difference"],
            )
        if not args.level:
            print(
                mode,
                trial.get("verdict"),
                case["gate"]["smaller"],
                case["gate"]["candidate"],
            )
