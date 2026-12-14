"""Check the unweighted opening control against the matching weighted run."""

import argparse
import hashlib
from pathlib import Path

import numpy as np
from assess import CATEGORIES
from native_opening import LEVELS, PARTIAL, read, receipt, require, save, setup, sha
from opening_gate import GRID, STAGES, evaluate, history

SPLIT = STAGES.index("recontact")


def prefix(a, b, folders, *, split=SPLIT):
    left, right = a["stages"][:split], b["stages"][:split]
    require(left == right, "different stages before " + STAGES[split])
    count = sum(row["accepted"] for row in left)
    digest = hashlib.sha256()
    with (
        (folders[0] / "dissipation.jsonl").open("rb") as f,
        (folders[1] / "dissipation.jsonl").open("rb") as g,
    ):
        for _ in range(count):
            line = f.readline()
            require(
                line.endswith(b"\n") and line == g.readline(),
                "different work before " + STAGES[split],
            )
            digest.update(line)
    return {"accepted": count, "work_sha256": digest.hexdigest()}


def fields(a, b, *, split=SPLIT):
    require(
        a.meta["fields"].keys() == b.meta["fields"].keys(), "different native fields"
    )
    length = min(a.count, b.count)
    count = min(split * GRID, length)
    first = None
    mismatches = {}
    for key in a.meta["fields"]:
        left, right = a.grid(key, GRID)[:length], b.grid(key, GRID)[:length]
        require(
            np.array_equal(left[:count], right[:count]),
            "different pre-" + STAGES[split] + " " + key,
        )
        if length > count:
            diff = (left[count:] != right[count:]).reshape(length - count, -1)
            if key in CATEGORIES:
                mismatches[key] = int(diff.sum())
            changed = np.flatnonzero(diff.any(axis=1))
            if changed.size:
                idx = count + int(changed[0])
                if first is None or idx < first:
                    first = idx
    location = None
    if first is not None:
        stage, sample = divmod(first, GRID)
        location = {"stage": STAGES[stage], "sample": sample + 1}
    return {
        "common_prefix": count,
        "first_difference": location,
        "category_mismatches": mismatches,
    }


def native(folder, n, control, *, partial=False):
    config, _ = setup(n, control=control, partial=partial)
    stamp = receipt(folder, n, control=control, partial=partial)
    require(stamp == read(folder / "receipt.json"), "changed receipt")
    options = read(folder / "options.json")
    require(
        options
        == {
            "full_field_grid": GRID,
            "dissipation_history": str(folder / "dissipation.jsonl"),
        },
        "changed options",
    )
    report, series = history(folder, config, stamp["dissipation.jsonl"])
    report.update(receipt=stamp, fields=series.meta)
    return report, series


def difference(a, b):
    """Fractional change from the control. Undefined when the control norm is zero."""
    return {
        name: {
            "unweighted": a[name],
            "weighted": b[name],
            "fractional_change": (b[name] / a[name] - 1) if a[name] else None,
        }
        for name in ("coarse_norm", "fine_norm")
    } | {"cosines": [a["cosine"], b["cosine"]], "passes": [a["meets"], b["meets"]]}


def compare(a, b):
    out = {}
    for key in ("reaction", "plastic_dissipation"):
        x, y = a["fields"][key], b["fields"][key]
        out[key] = {
            "common": difference(x["common"], y["common"]),
            "recontact": difference(
                x["by_stage"]["recontact"], y["by_stage"]["recontact"]
            ),
        }
    return out


def audit(control, weighted, reference, sizes=LEVELS, *, partial=False, histories=None):
    parent = read(reference)
    require(
        parent["opening"] == (PARTIAL if partial else 0.75)
        and tuple(parent["levels"]) == tuple(map(str, sizes)),
        "wrong weighted study",
    )
    rows, baseline, candidate, trials, matches = {}, [], [], {}, {}
    for n in sizes:
        key = str(n)
        pair = (control / key, weighted / key)
        a, x = native(pair[0], n, True, partial=partial)
        b, y = native(pair[1], n, False, partial=partial)
        expected = parent["levels"][key]
        require(
            b == {k: v for k, v in expected.items() if k != "matching_prefix"},
            "different weighted level",
        )
        matches[key] = {
            **prefix(a, b, pair),
            **fields(x, y),
            "extra_attempts": b["attempts"] - a["attempts"],
            "extra_accepted": b["accepted"] - a["accepted"],
        }
        rows[key], trials[key] = a, expected
        baseline.append(x)
        candidate.append(y)
        if histories is not None:
            histories[n] = x, y
    before = evaluate(rows, baseline, partial=partial)
    after = evaluate(trials, candidate, partial=partial)
    require(after == parent, "different weighted assessment")
    out = {
        "weighted_sha256": sha(reference),
        "matches": matches,
        "control": before,
        "weighted_passed": after["passed"],
    }
    if "verdict" in before and "verdict" in after:
        out["comparison"] = compare(before, after)
    return out


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    for k in ("control", "weighted", "reference", "output"):
        cli.add_argument(k, type=Path)
    cli.add_argument("--level", type=int, choices=LEVELS)
    cli.add_argument("--partial", action="store_true")
    cli.add_argument("--check", action="store_true")
    args = cli.parse_args()
    result = audit(
        args.control,
        args.weighted,
        args.reference,
        (args.level,) if args.level else LEVELS,
        partial=args.partial,
    )
    if args.check:
        require(read(args.output) == result, "changed comparison")
    else:
        save(args.output, result)
    print(result["matches"])
    print("control", result["control"]["passed"], "weighted", result["weighted_passed"])
