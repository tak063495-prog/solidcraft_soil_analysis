"""Audit native opening histories on the same grids and thresholds as 100%."""

import argparse
import json
from pathlib import Path

import numpy as np
from assess import CAP, GRID, STAGES, Fields, History, reassemble, score
from native_opening import LEVELS, PARTIAL, read, receipt, require, save, setup, sha
from reload_pair_audit import stage_verdict
from weighted_native import REFERENCE, inputs, verify


def stages(data):
    require(
        data["seed_queries"] == data["arc_reviews"] == 0
        and [r["stage"] for r in data["stages"]] == list(STAGES),
        "different study",
    )
    running = True
    for r in data["stages"]:
        attempts, accepted = r["attempts"], r["accepted"]
        rejected = list(r["rejections"].values())
        require(
            all(type(x) is int and x >= 0 for x in [attempts, accepted, *rejected])
            and accepted + sum(rejected) == attempts
            and (running or attempts == 0),
            "inconsistent counts",
        )
        end = r["last_accepted"]
        require(
            ((accepted == 0 and end is None) or (accepted > 0 and 0 < end <= 1))
            and 0 <= r["max_force"] <= 1e-10,
            "invalid accepted state",
        )
        running = running and end == 1
    require(
        data["complete"] is running and (data["stop"] is None) == running, "completion"
    )
    return {
        "accepted": sum(r["accepted"] for r in data["stages"]),
        "attempts": sum(r["attempts"] for r in data["stages"]),
        "within_cap": all(r["attempts"] <= CAP for r in data["stages"]),
        "complete": running,
        "stop": data["stop"],
        "stages": data["stages"],
    }


def check_accepted(stream, results, n, grid):
    """Recover all prescribed coordinates, including sub-grid steps at N512/1024."""
    previous = np.zeros(32)
    index = 0
    for j, row in enumerate(results):
        last = 0.0
        next_target = 1
        for _ in range(row["accepted"]):
            line = stream.readline()
            require(line.endswith(b"\n"), "truncated accepted history")
            number, t, work = json.loads(line)
            values = np.asarray(work)
            require(
                number == j and last < t <= 1 and t <= next_target / n,
                "wrong stage or skipped target",
            )
            require(
                values.shape == (32,)
                and values.dtype.kind in "fiu"
                and np.isfinite(values).all()
                and np.all(values >= previous),
                "invalid cumulative work",
            )
            previous, last = values, t
            if t == next_target / n:
                next_target += 1
            if float(t * GRID).is_integer():
                require(
                    index < len(grid) and np.array_equal(grid[index], values),
                    "different work",
                )
                index += 1
        require(last == (row["last_accepted"] or 0), "different final progress")
    require(index == len(grid) and not stream.read(1), "different accepted count")


def contact_summary(status):
    require(
        status.ndim == 2 and status.shape[1] == 32 and np.isin(status, [0, 1, 2]).all(),
        "invalid contact field",
    )
    start = STAGES.index("open") * GRID
    end = STAGES.index("recontact") * GRID
    result = {}
    for label, segment in (
        ("open", status[start:end]),
        ("recontact", status[end : end + GRID]),
    ):
        counts = (segment == 0).sum(axis=1)

        def first(mask):
            ids = np.flatnonzero(mask)
            return int(ids[0]) + 1 if ids.size else None

        result[label] = {
            "samples": len(counts),
            "first_partial": first((counts > 0) & (counts < 32)),
            "first_all_open": first(counts == 32),
            "first_all_closed": first(counts == 0),
            "maximum_open": int(counts.max()) if len(counts) else None,
            "open_at_end": int(counts[-1]) if len(counts) == GRID else None,
        }
    return result


def history(folder, config, expected):
    result = read(folder / "result.json")
    report = stages(result)
    h = History(folder / "fields", "native", GRID, result["stages"])
    shapes = Fields(folder / "fields", GRID, "native").shapes
    require(
        len(shapes) == 22
        and {k: tuple(v["shape"]) for k, v in h.meta["fields"].items()} == shapes,
        "different field layout",
    )
    n = round(1 / config["settings"]["initial_increment"])
    path = folder / "dissipation.jsonl"
    require(n in LEVELS and sha(path) == expected, "wrong dissipation history")
    with path.open("rb") as stream:
        check_accepted(stream, result["stages"], n, h.grid("plastic_dissipation", GRID))
    if h.count:
        report["reassembly"] = reassemble(h, config)
    if config["stages"][1]["target_factor"] == PARTIAL:
        report["contact"] = contact_summary(h.grid("contact_status", GRID))
    return report, h


def compare_prefix(left, right):
    require(
        left.meta["fields"].keys() == right.meta["fields"].keys(), "different fields"
    )
    count = min(2 * GRID, right.count)
    for key in left.meta["fields"]:
        old, new = left.grid(key, GRID), right.grid(key, GRID)
        require(
            np.array_equal(old[:count], new[:count]), "different pre-opening " + key
        )
        if key == "u" and right.count > count:
            require(not np.array_equal(old[count], new[count]), "unchanged opening")
    return count


def level(root, parent, n, *, partial=False):
    folder = root / str(n)
    base = parent / f"weighted-native-{n}"
    config, original = setup(n, partial=partial)
    stamp = receipt(folder, n, partial=partial)
    require(stamp == read(folder / "receipt.json"), "changed native run")
    require(
        original == read(base / "verified.json")
        and verify(base, n)
        == {k: v for k, v in original.items() if k != "driver_sha256"},
        "wrong native parent",
    )
    prior, control = history(base, inputs(n)[0], original["dissipation_sha256"])
    require(
        prior["within_cap"]
        and prior["complete"]
        and prior["reassembly"] == read(REFERENCE)["levels"][str(n)]["reassembly"],
        "different 100% reference",
    )
    report, candidate = history(folder, config, stamp["dissipation.jsonl"])
    if report["complete"] or report["stages"][2]["attempts"] > 0:
        require(prior["stages"][:2] == report["stages"][:2], "different stage prefix")
    report.update(
        receipt=stamp,
        fields=candidate.meta,
        matching_prefix=compare_prefix(control, candidate),
    )
    return report, control, candidate


def assess(root, parent, sizes=LEVELS, *, partial=False):
    rows, controls, tests = {}, [], []
    for n in sizes:
        item, control, candidate = level(root, parent, n, partial=partial)
        rows[str(n)] = item
        controls.append(control)
        tests.append(candidate)
    if tuple(sizes) == tuple(LEVELS):
        reference = read(REFERENCE)
        require(
            all(reference[k] == v for k, v in score(controls).items()),
            "different control scores",
        )
    return evaluate(rows, tests, partial=partial)


def evaluate(rows, tests, *, partial=False):
    """Score only a complete ordered triplet. Keep stops and cap overruns visible."""
    require(len(rows) == len(tests) and len(rows) in (1, 3), "invalid level count")
    report = {"opening": PARTIAL if partial else 0.75, "cap": CAP, "levels": rows}
    if partial:
        counts = [row["contact"]["open"]["open_at_end"] for row in rows.values()]
        report["all_endpoints_partial"] = (
            all(0 < c < 32 for c in counts) if None not in counts else None
        )
    if len(rows) == 3:
        require(tuple(rows) == tuple(map(str, LEVELS)), "wrong level order")
        if all(item["complete"] for item in rows.values()):
            report.update(score(tests))
            report["verdict"] = stage_verdict(report)
    report["passed"] = None
    if not all(row["within_cap"] and row["complete"] for row in rows.values()):
        report["passed"] = False
    elif "verdict" in report:
        report["passed"] = report["verdict"]["all_passed"]
    return report


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    for k in ("root", "parent", "output"):
        cli.add_argument(k, type=Path)
    cli.add_argument("--level", type=int, choices=LEVELS)
    cli.add_argument("--partial", action="store_true")
    cli.add_argument("--check", action="store_true")
    args = cli.parse_args()
    result = assess(
        args.root,
        args.parent,
        (args.level,) if args.level else LEVELS,
        partial=args.partial,
    )
    if args.check:
        require(result == read(args.output), "different assessment")
    else:
        save(args.output, result)
    for n, row in result["levels"].items():
        print(
            n,
            row["attempts"],
            row["accepted"],
            row["matching_prefix"],
            row["complete"],
            row["within_cap"],
        )
    print(json.dumps(result.get("verdict")), "passed", result["passed"])
