"""Verify two initial shear controls, retaining the original eight comparisons."""

import argparse
import math
from pathlib import Path

import numpy as np
from bridge_residual import reaction_parts, reactions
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
from closed_work_gaps import GRID, PAIRS, STAGES
from opening_gate import evaluate
from recontact_bridge_audit import check_work, load, shared
from recontact_carry import load_values
from shear_floor_controls import FLOORS, PIN, configuration, reference, solver
from shear_history import analyze
from sliding_cap_audit import check_shear, compare_limits
from work_attribution import compare

OUT = HERE / "shear-floor-controls.json"
SPLIT = STAGES.index("shear")


def check_reaction(data, trials):
    require(tuple(data) == tuple(PAIRS), "wrong reaction pairs")
    for pair, v in data.items():
        a, b = (
            t["fields"]["reaction"]["by_stage"]["recontact"][pair + "_norm"] ** 2
            for t in trials
        )
        require(
            len(v["samples"]) == GRID
            and len(v["nodes"]) == 54
            and tuple(v["parts"])
            == ("all_open", "partial", "closed_start", "closed_tail")
            and all(len(p) == 2 for p in v["parts"].values())
            and v["total"]
            == sum(v["samples"])
            == sum(v["nodes"])
            == sum(map(sum, v["parts"].values()))
            and math.isclose(
                v["total"] / 2 ** v["denominator_power"],
                b - a,
                rel_tol=0,
                abs_tol=1e-12 * (a + b),
            ),
            "wrong reaction contributions",
        )


def validate(report):
    old, build = reference()
    base = read(ORIGINAL)
    require(
        report["sources"] == [BASE_SHA, PIN]
        and report["build"] == build
        and tuple(report["cases"]) == tuple(FLOORS),
        "wrong shear controls",
    )
    check_shear(report["lower"], old)
    for mode, case in report["cases"].items():
        trial = case["trial"]
        require(
            list(trial["levels"]) == list(case["shared"]) == list(map(str, LEVELS)),
            "missing levels",
        )
        for n in LEVELS:
            k = str(n)
            row = trial["levels"][k]
            verify_level(row)
            stamp = row["receipt"]
            require(
                stamp["level"] == n
                and stamp["driver_sha256"] == build["driver_sha256"]
                and stamp["input.json"] == input_hash(configuration(n, mode)),
                "wrong shear input",
            )
            match = case["shared"][k]
            require(
                row["stages"][0] == old["levels"][k]["stages"][0]
                and match["accepted"] == row["stages"][0]["accepted"]
                and match["common_prefix"] == GRID
                and match["work_sha256"]
                == report["cases"]["default"]["shared"][k]["work_sha256"],
                "wrong geostatic prefix",
            )
        gate = decision(base, trial)
        require(gate == case["gate"], "changed original gate")
        if gate["comparison"] is None:
            require(set(case) == {"trial", "gate", "shared"}, "scored stopped path")
            continue
        check_shear(case["shear"], trial)
        require(
            case["limits"]
            == compare_limits(
                report["lower"], case["shear"], trial, equal_until_slip=False
            ),
            "different shear widths",
        )
        require(tuple(case["work"]) == ("baseline", "lower"), "missing work comparison")
        for name, ref in (("baseline", base), ("lower", old)):
            check_work(case["work"][name], (ref, trial))
        check_reaction(case["reaction"], (base, trial))


def measure(original, prior, root, driver, levels=LEVELS):
    full = tuple(levels) == LEVELS
    require(full or len(levels) == 1 and levels[0] in LEVELS, "wrong levels")
    old, build = reference()
    base = read(ORIGINAL)
    prior = prior / "lower"
    require(
        solver(driver) == build
        and all(
            read(f / "build.json") == build
            for f in (prior, *(root / m for m in FLOORS))
        ),
        "different solver",
    )
    cases = {m: {"shared": {}} for m in FLOORS}
    report = {"sources": [BASE_SHA, PIN], "build": build, "cases": cases}
    rows = {m: {} for m in FLOORS}
    series = {m: [] for m in FLOORS}
    previous = []
    for n in levels:
        if (root / "stop").exists():
            raise InterruptedError("stopped before next level")
        k = str(n)
        ref = load(prior / k, n, "lower", build)
        require(ref[0] == old["levels"][k], "different lower history")
        previous.append(ref[1])
        for m in FLOORS:
            folder = root / m / k
            pair = load(folder, n, m, build, configure=configuration)
            rows[m][k] = pair[0]
            series[m].append(pair[1])
            cases[m]["shared"][k] = shared(ref, pair, [prior / k, folder], split=SPLIT)
    require(solver(driver) == build, "changed solver")

    def shear(folder, history, trial):
        return analyze(history, trial, [folder / str(n) for n in LEVELS])

    if full:
        require(evaluate(old["levels"], previous) == old, "changed lower scores")
        report["lower"] = shear(prior, previous, old)
        refs = {
            "baseline": (base, load_values(original, base)),
            "lower": (old, load_values(prior, old)),
        }
        before = reactions(original, base)
    for m, case in cases.items():
        trial = evaluate(rows[m], series[m])
        case["trial"] = trial
        if not full:
            require(
                "verdict" not in trial and trial["passed"] is not True,
                "scored single level",
            )
            continue
        case["gate"] = decision(base, trial)
        if case["gate"]["comparison"] is None:
            continue
        case["shear"] = shear(root / m, series[m], trial)
        case["limits"] = compare_limits(
            report["lower"], case["shear"], trial, equal_until_slip=False
        )
        values = load_values(root / m, trial)
        case["work"] = {
            name: compare(np.stack([data, values]), (ref, trial))
            for name, (ref, data) in refs.items()
        }
        case["reaction"] = reaction_parts(
            np.stack([before, reactions(root / m, trial)]), (base, trial)
        )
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
        p.error("choose a separate file for a single level")
    data = measure(
        a.original, a.prior, a.root, a.driver, (a.level,) if a.level else LEVELS
    )
    if a.check:
        require(data == read(a.output), "different shear results")
    else:
        save(a.output, data)
    for m, case in data["cases"].items():
        t = case["trial"]
        for k, row in t["levels"].items():
            print(
                m,
                k,
                row["complete"],
                row["attempts"],
                row["accepted"],
                case["shared"][k]["first_difference"],
            )
        if not a.level:
            print(
                m,
                t.get("meets_on_prefix"),
                t.get("verdict", {}).get("passed"),
                case["gate"]["smaller"],
                case["gate"]["candidate"],
            )
