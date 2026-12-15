"""Check paired recontact runs against the saved middle condition and original gates."""

import argparse
import hashlib
import json
from itertools import zip_longest
from pathlib import Path

import numpy as np
from closed_proposal import (
    CAP,
    HERE,
    LEVELS,
    MID,
    MODES,
    ORIGINAL,
    build_id,
    configuration,
    input_hash,
    read,
    receipt,
    require,
    save,
    sha,
)
from graded_comparison import gaps
from opening_gate import GRID, STAGES, evaluate, history
from opening_matrix import verified
from opening_pair import fields, prefix
from recontact_carry import decompose_history
from recontact_intervals import (
    after_closure,
    interval_partition,
    repeated_tail,
    scaled_dot,
)
from recontact_windows import INDEX, status_groups

OUT = HERE / "closed-proposal.json"
START = INDEX * GRID


def contact_steps(folder, n, series):
    """Record the actual accepted grid, independent of proposed increments."""
    states = series.grid("contact_status", GRID)[START : START + GRID]
    require(
        states.shape == (GRID, 32) and np.isin(states, [0, 1, 2]).all(),
        "invalid contact states",
    )
    closed = np.flatnonzero(np.all(states != 0, axis=1))
    first = int(closed[0]) + 1 if closed.size else None
    with (folder / "dissipation.jsonl").open("rb") as stream:
        positions = [t for stage, t, _ in map(json.loads, stream) if stage == INDEX]
    return {
        "first_all_closed": first,
        "accepted": len(positions),
        "after_first_closed_endpoint": after_closure(positions, n, first)
        if first
        else None,
        **repeated_tail(positions, n),
    }


def first_work_difference(folders):
    """Locate the first changed accepted recontact coordinate or work vector."""

    def lines(folder):
        with (folder / "dissipation.jsonl").open("rb") as stream:
            for line in stream:
                stage, t, _ = json.loads(line)
                if stage > INDEX:
                    return
                if stage == INDEX:
                    yield line, t

    digest = hashlib.sha256()
    common = 0
    previous = 0.0
    difference = None
    for a, b in zip_longest(*(lines(f) for f in folders)):
        if a != b:
            difference = {
                "from": previous,
                "control": a[1] if a else None,
                "capped": b[1] if b else None,
            }
            break
        digest.update(a[0])
        previous = a[1]
        common += 1
    return {"same_accepted": common, "sha256": digest.hexdigest(), "next": difference}


def level(root, n, digest):
    old = read(MID)["recontact_75_mid"]["levels"][str(n)]
    folders = [root / q / str(n) for q in MODES]
    results, histories, steps = {}, {}, {}
    for mode, folder in zip(MODES, folders, strict=True):
        rec = receipt(folder, n, mode, digest)
        require(read(folder / "receipt.json") == rec, "changed receipt")
        row, data = history(folder, configuration(n, mode), rec["dissipation.jsonl"])
        row.update(receipt=rec, fields=data.meta)
        if mode == "control":
            # The new driver digest and destination in options change, but no data may change.
            require(
                {**row, "receipt": old["receipt"]} == old,
                "different control fields or balance",
            )
        results[mode] = row
        histories[mode] = data
        if row["stages"][INDEX]["last_accepted"] == 1:
            steps[mode] = contact_steps(folder, n, data)
    a, b = results.values()
    common = {
        **prefix(a, b, folders),
        **fields(*histories.values()),
        "extra_attempts": b["attempts"] - a["attempts"],
        "extra_accepted": b["accepted"] - a["accepted"],
        "work_prefix": first_work_difference(folders),
        "recontact": steps,
    }
    require(common["common_prefix"] == START, "incomplete common prefix")
    return results, histories, common


def decision(base, result):
    require(
        result["cap"] == base["cap"] == CAP
        and result["opening"] == base["opening"] == 0.75
        and list(result["levels"]) == list(map(str, LEVELS)),
        "wrong trial",
    )
    completed = all(r["complete"] for r in result["levels"].values())
    below = all(
        r["within_cap"] and all(s["attempts"] <= CAP for s in r["stages"])
        for r in result["levels"].values()
    )
    if not completed:
        require(
            result["passed"] is False and "verdict" not in result,
            "scored stopped history",
        )
        return {"candidate": False, "smaller": None, "comparison": None}
    if not below:
        require(result["passed"] is False, "attempt cap exceeded")
        return {"candidate": False, "smaller": None, "comparison": None}
    numbers = verified(result)
    correct = (
        below and numbers["passed"] == len(STAGES) * 22 and numbers["common"] == 22
    )
    require(result["passed"] is correct, "incorrect gate")
    comparison, smaller = gaps(base, result)
    return {
        "comparison": comparison,
        "smaller": smaller,
        "candidate": correct and smaller == 8,
    }


def measure(root, driver, levels=LEVELS, *, source_root=None):
    build = build_id(driver, source_root=source_root)
    require(
        all(read(root / mode / "build.json") == build for mode in MODES),
        "unmatched build",
    )
    previous = read(MID)["recontact_75_mid"]
    rows = {q: {} for q in MODES}
    histories = {q: [] for q in MODES}
    match = {}
    for n in levels:
        results, series, comparison = level(root, n, build["driver_sha256"])
        match[str(n)] = comparison
        for q in MODES:
            rows[q][str(n)] = results[q]
            histories[q].append(series[q])
    require(
        build_id(driver, source_root=source_root) == build,
        "changed executable or source",
    )
    report = {
        "build": build,
        "original_sha256": sha(ORIGINAL),
        "middle_sha256": sha(MID),
        "paired": match,
        "control_receipts": {n: e["receipt"] for n, e in rows["control"].items()},
        "capped": evaluate(rows["capped"], histories["capped"]),
    }
    if tuple(levels) != LEVELS:
        require(
            len(levels) == 1 and "verdict" not in report["capped"],
            "not a full assessment",
        )
        return report
    control = evaluate(rows["control"], histories["control"])
    require(
        {**control, "levels": previous["levels"]} == previous,
        "inconsistent control scores",
    )
    trial = report["capped"]
    report.update(decision(read(ORIGINAL), trial))
    if report["comparison"] is not None:

        def stack(mode, key):
            return np.stack([h.grid(key, GRID) for h in histories[mode]])

        masks, contact = status_groups(
            np.stack(
                [stack(q, "contact_status")[:, START : START + GRID] for q in MODES]
            )
        )
        report["contact"] = contact
        report["carry"] = {
            q: decompose_history(stack(q, "plastic_dissipation"), run)
            for q, run in zip(MODES, (control, trial), strict=True)
        }
        require(
            report["carry"]["control"]
            == read(HERE / "recontact-mid-diagnosis.json")["carry"]["trial"],
            "changed control work",
        )
        report["intervals"] = interval_partition(
            np.stack([stack(q, "plastic_dissipation") for q in MODES]),
            masks,
            report["carry"]["control"],
            report["carry"]["capped"],
        )
    validate(report)
    return report


def validate(report):
    """Verify the archived summary without reading the local working directories."""
    trial = report["capped"]
    parent = read(MID)
    require(
        sha(ORIGINAL) == report["original_sha256"] == parent["reference"]
        and sha(MID) == report["middle_sha256"]
        and list(report["paired"])
        == list(report["control_receipts"])
        == list(map(str, LEVELS)),
        "different comparison sources",
    )
    for n in LEVELS:
        key = str(n)
        a = parent["recontact_75_mid"]["levels"][key]
        b = trial["levels"][key]
        old = a["receipt"]
        left = report["control_receipts"][key]
        right = b["receipt"]
        pair = report["paired"][key]
        require(
            all(
                old[k] == left[k]
                for k in old
                if k not in ("options.json", "driver_sha256")
            )
            and left["driver_sha256"]
            == right["driver_sha256"]
            == report["build"]["driver_sha256"]
            and right["level"] == n
            and right["input.json"] == input_hash(configuration(n, "capped")),
            "different control or candidate",
        )
        require(
            a["stages"][:INDEX] == b["stages"][:INDEX]
            and pair["work_sha256"] == parent["comparison"][key]["work_sha256"]
            and pair["common_prefix"] == START
            and pair["accepted"] == parent["comparison"][key]["accepted"]
            and pair["extra_attempts"] == b["attempts"] - a["attempts"]
            and pair["extra_accepted"] == b["accepted"] - a["accepted"],
            "unmatched prefix or counts",
        )
        for mode, level in zip(MODES, (a, b), strict=True):
            shared = pair["work_prefix"]
            count = level["stages"][INDEX]["accepted"]
            edge = shared["next"]
            require(
                0 <= shared["same_accepted"] <= count
                and (
                    (shared["same_accepted"] == count)
                    if edge is None or edge[mode] is None
                    else (
                        shared["same_accepted"] < count
                        and 0 <= edge["from"] < edge[mode] <= 1
                    )
                ),
                "inconsistent accepted prefix",
            )
            if level["stages"][INDEX]["last_accepted"] == 1:
                steps = pair["recontact"][mode]
                require(
                    steps["accepted"] == level["stages"][INDEX]["accepted"]
                    and 1 <= steps["first_interval"] <= GRID
                    and all(0 < v <= 1 for v in steps["widths_times_N"])
                    and sum(steps["widths_times_N"]) == n / GRID,
                    "wrong final interval",
                )
        require(
            b["reassembly"]["measured"] == b["fields"]["count"]
            and len(b["fields"]["fields"]) == 22
            and (not b["complete"] or b["fields"]["count"] == GRID * len(STAGES)),
            "incomplete balance",
        )
    gate = decision(read(ORIGINAL), trial)
    require(
        all(report[k] == v for k, v in gate.items()), "wrong comparison or candidate"
    )
    if gate["comparison"] is None:
        require(
            not any(k in report for k in ("carry", "intervals", "contact")),
            "premature work comparison",
        )
        return
    require(
        report["carry"]["control"]
        == read(HERE / "recontact-mid-diagnosis.json")["carry"]["trial"],
        "unverified work control",
    )
    for stage, entry in report["carry"]["capped"]["stages"].items():
        require(
            trial["fields"]["plastic_dissipation"]["by_stage"][stage]
            == {"points": GRID, **entry["cumulative"]},
            "wrong work score",
        )
    power = report["intervals"]["denominator_power_of_two"]
    require(
        0 <= power <= 2200
        and set(report["intervals"]["stages"]) == set(STAGES[INDEX + 1 :]),
        "wrong interval stages",
    )
    for stage, row in report["intervals"]["stages"].items():
        before, after = [scaled_dot(report["carry"][q], stage, power) for q in MODES]
        require(
            (int(row["before"]), int(row["after"])) == (before, after)
            and sum(sum(map(int, v)) for v in row["parts"].values()) == after - before,
            "incorrect signed change",
        )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("root", type=Path)
    parser.add_argument("driver", type=Path)
    parser.add_argument("--level", type=int, choices=LEVELS)
    parser.add_argument("--output", type=Path)
    parser.add_argument("--check", action="store_true")
    parser.add_argument(
        "--source-root", type=Path, help="archived source for --check only"
    )
    args = parser.parse_args()
    if args.source_root and not args.check:
        parser.error("--source-root requires --check")
    if args.level and not args.output:
        parser.error("single levels need a separate --output path")
    path = args.output or OUT
    require(
        not args.level or path.resolve() != OUT.resolve(),
        "partial output cannot replace full assessment",
    )
    data = measure(
        args.root,
        args.driver,
        (args.level,) if args.level else LEVELS,
        source_root=args.source_root,
    )
    if args.check:
        require(read(path) == data, "changed paired report")
    else:
        save(path, data)
    for n, item in data["paired"].items():
        print(
            n,
            item["first_difference"],
            item["extra_attempts"],
            item["recontact"].get("capped"),
        )
    if not args.level:
        print(data["capped"].get("verdict"), data["smaller"], data["candidate"])
