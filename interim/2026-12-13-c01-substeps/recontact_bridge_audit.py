"""Check 0.75 recontact subdivisions against the restored path and the frozen baseline."""

import argparse
import math
from pathlib import Path

import numpy as np
from closed_audit_pair import decision
from closed_loading import (
    BASE_SHA,
    HERE,
    LEVELS,
    ORIGINAL,
    input_hash,
    read,
    require,
    save,
)
from closed_loading_audit import verify_level
from closed_work_gaps import FIELD, GRID, PAIRS, STAGES, ZONES
from opening_gate import evaluate, history
from opening_pair import fields, prefix
from recontact_bridge import FLOORS, PIN, configuration, reference, solver
from recontact_carry import load_values
from sliding_cap import record
from sliding_cap_audit import inspect
from work_attribution import compare, widths

OUT = HERE / "recontact-bridge.json"
SPLIT = STAGES.index("recontact")


def load(folder, n, mode, build, *, configure=configuration):
    data = configure(n, mode)
    stamp = record(folder, n, data, build)
    require(stamp == read(folder / "receipt.json"), "different recontact receipt")
    row, h = history(folder, data, stamp["dissipation.jsonl"])
    row.update(receipt=stamp, fields=h.meta)
    verify_level(row)
    return row, h


def shared(previous, current, paths, *, split=SPLIT):
    first, a = previous
    second, b = current
    return {**prefix(first, second, paths, split=split), **fields(a, b, split=split)}


def check_work(result, trials):
    require(tuple(result) == tuple(PAIRS), "missing adjacent comparison")
    for pair, row in result.items():
        common = row["common"]
        observed = row["observed"]
        parts = row["sources"]
        require(
            list(observed) == list(STAGES)
            and list(parts) == list(common["parts"]) == list(ZONES)
            and sum(observed.values()) == common["total"],
            "different observed sum",
        )
        scale = 2 ** common["denominator_power"]
        for key, trial in zip(("before", "after"), trials, strict=True):
            require(
                math.isclose(
                    common[key],
                    trial["fields"][FIELD]["common"][pair + "_norm"],
                    rel_tol=1e-12,
                ),
                "wrong overall gap",
            )
        for stage, total in observed.items():
            before, after = [
                r["fields"][FIELD]["by_stage"][stage][pair + "_norm"] ** 2
                for r in trials
            ]
            require(
                sum(sum(v.get(stage, ())) for v in parts.values()) == total
                and abs(total / scale - (after - before)) <= 1e-12 * (after + before),
                "wrong stage work",
            )
        for zone, values in parts.items():
            require(
                list(values)
                == [s for j, s in enumerate(STAGES) if (j + 1) * GRID > ZONES[zone][0]]
                and list(map(sum, zip(*values.values(), strict=True)))
                == common["parts"][zone]
                and len(common["parts"][zone]) == 2,
                "wrong source sequence",
            )
        require(
            list(map(sum, zip(*common["parts"].values(), strict=True)))
            == common["levels"]
            and sum(common["levels"]) == common["total"],
            "unbalanced levels",
        )


def validate(report):
    old, build = reference()
    base = read(ORIGINAL)
    require(
        report["sources"] == [BASE_SHA, PIN]
        and report["build"] == build
        and list(report["cases"]) == list(FLOORS),
        "different recontact comparison",
    )
    for mode, case in report["cases"].items():
        trial = case["trial"]
        require(
            list(trial["levels"]) == list(case["shared"]) == list(map(str, LEVELS)),
            "missing level",
        )
        for n in LEVELS:
            key = str(n)
            row = trial["levels"][key]
            stamp = row["receipt"]
            verify_level(row)
            require(
                stamp["level"] == n
                and stamp["driver_sha256"] == build["driver_sha256"]
                and stamp["input.json"] == input_hash(configuration(n, mode)),
                "wrong case input",
            )
            match = case["shared"][key]
            start = row["stages"][:SPLIT]
            require(
                start == old["levels"][key]["stages"][:SPLIT]
                and match["accepted"] == sum(s["accepted"] for s in start)
                and match["common_prefix"] == SPLIT * GRID
                and match["work_sha256"]
                == report["cases"]["lower"]["shared"][key]["work_sha256"],
                "wrong opening prefix",
            )
        gate = decision(base, trial)
        require(gate == case["gate"], "wrong strict comparison")
        if gate["comparison"] is None:
            require(
                "work" not in case and "widths_times_N" not in case, "premature results"
            )
            continue
        require(
            tuple(case["work"]) == ("baseline", "restored"),
            "wrong comparison histories",
        )
        for name, ref in (("baseline", base), ("restored", old)):
            check_work(case["work"][name], (ref, trial))
        for n in LEVELS:
            key = str(n)
            runs = case["widths_times_N"][key]
            require(list(runs) == list(STAGES[SPLIT:]), "wrong width stages")
            for j, stage in enumerate(STAGES[SPLIT:], SPLIT):
                last = count = 0
                for end, steps in runs[stage]:
                    require(
                        last < end <= GRID
                        and all(0 < x <= 1 for x in steps)
                        and math.fsum(steps) == n / GRID,
                        "invalid widths",
                    )
                    count += (end - last) * len(steps)
                    last = end
                require(
                    last == GRID
                    and count == trial["levels"][key]["stages"][j]["accepted"],
                    "wrong width counts",
                )


def measure(original, prior, root, driver, levels=LEVELS):
    full = tuple(levels) == LEVELS
    require(full or len(levels) == 1 and levels[0] in LEVELS, "wrong triplet")
    old, build = reference()
    base = read(ORIGINAL)
    require(
        solver(driver) == build
        and all(
            read(folder / "build.json") == build
            for folder in (prior / "restored", *(root / m for m in FLOORS))
        ),
        "wrong build",
    )
    rows = {m: {} for m in FLOORS}
    series = {m: [] for m in FLOORS}
    control = []
    cases = {m: {"shared": {}} for m in FLOORS}
    report = {"sources": [BASE_SHA, PIN], "build": build, "cases": cases}
    for n in levels:
        key = str(n)
        if (root / "stop").exists():
            raise InterruptedError("stopped before next level")
        start = prior / "restored" / key
        ref = inspect(start, n, "restored", build)
        require(ref[0] == old["levels"][key], "changed restored level")
        control.append(ref[1])
        for mode in FLOORS:
            path = root / mode / key
            row, h = load(path, n, mode, build)
            rows[mode][key] = row
            series[mode].append(h)
            cases[mode]["shared"][key] = shared(ref, (row, h), [start, path])
    require(solver(driver) == build, "changed build")
    if full:
        require(evaluate(old["levels"], control) == old, "wrong restored scores")
        refs = {
            "baseline": (base, load_values(original, base)),
            "restored": (old, load_values(prior / "restored", old)),
        }
    for mode, case in cases.items():
        trial = evaluate(rows[mode], series[mode])
        case["trial"] = trial
        if not full:
            require(
                "verdict" not in trial and trial["passed"] is not True,
                "single level scored",
            )
            continue
        case["gate"] = decision(base, trial)
        if case["gate"]["comparison"] is not None:
            values = load_values(root / mode, trial)
            case["widths_times_N"] = widths(root / mode, trial)
            case["work"] = {
                name: compare(np.stack([data, values]), (ref, trial))
                for name, (ref, data) in refs.items()
            }
    if full:
        validate(report)
    return report


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    for name in ("original", "prior", "root", "driver"):
        p.add_argument(name, type=Path)
    p.add_argument("--level", type=int, choices=LEVELS)
    p.add_argument("--output", type=Path, default=OUT)
    p.add_argument("--check", action="store_true")
    a = p.parse_args()
    if a.level and a.output.resolve() == OUT.resolve():
        p.error("choose separate output for one level")
    data = measure(
        a.original, a.prior, a.root, a.driver, (a.level,) if a.level else LEVELS
    )
    if a.check:
        require(data == read(a.output), "different recontact results")
    else:
        save(a.output, data)
    for name, case in data["cases"].items():
        t = case["trial"]
        for key, row in t["levels"].items():
            print(
                name,
                key,
                row["complete"],
                row["attempts"],
                row["accepted"],
                case["shared"][key]["first_difference"],
            )
        if not a.level:
            print(
                name,
                t.get("meets_on_prefix"),
                t.get("verdict", {}).get("passed"),
                case["gate"]["smaller"],
                case["gate"]["candidate"],
            )
