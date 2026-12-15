"""Audit two capped shear paths, their shared prefix and the unchanged C-01 gates."""

import argparse
import math
from pathlib import Path

from closed_audit_pair import decision
from closed_loading import BASE_SHA, HERE, input_hash, parent, sha
from closed_loading_audit import comparison, inspect_level, verify_level
from opening_gate import GRID, evaluate, history
from opening_pair import fields, prefix
from shear_history import KEYS, analyze
from shear_history import OUT as SHEAR
from sliding_cap import (
    LEVELS,
    MODES,
    PREVIOUS_SHA,
    configuration,
    read,
    receipt,
    references,
    require,
    save,
    solver,
)

OUT = HERE / "sliding-cap.json"
SHEAR_SHA = "9793226dc9740cf37d6973b4bab25d7a07e41fc3b16dc9ac43bf5f5b2879a96f"
SOURCES = [BASE_SHA, PREVIOUS_SHA, SHEAR_SHA]
DRIVER = "5355c4353e7e0e17c3e266e599a20c139992aa2c9dd9746d34946c54c73abe84"
CHANGES = {
    "src/stages.rs": "5b023b2a7a40c0eeaa2e9e8332a839d2b55b425a832507beac79f8a02727813c",
    "src/stages_joint_path_error.rs": "0fd2d4fdb754066ea98db8a221c19a65792d3f2243acdf2c915e0cafd3b3b93e",
}


def inspect(folder, n, mode, build):
    stamp = receipt(folder, n, mode, build)
    require(stamp == read(folder / "receipt.json"), "different receipt")
    row, h = history(folder, configuration(n, mode), stamp["dissipation.jsonl"])
    row.update(receipt=stamp, fields=h.meta)
    verify_level(row)
    return row, h


def expand(widths, n):
    values = []
    for end, pieces in widths["runs"]:
        require(
            len(values) < end <= GRID
            and all(0 < x <= 1 for x in pieces)
            and math.fsum(pieces) == n / GRID,
            "wrong accepted widths",
        )
        values.extend([pieces] * (end - len(values)))
    require(len(values) == GRID, "missing widths")
    return values


def limits(shear, trial):
    require(sha(SHEAR) == SHEAR_SHA, "different shear reference")
    old = read(SHEAR)["cases"]["floor"]
    return compare_limits(old, shear, trial, equal_until_slip=True)


def compare_limits(old, shear, trial, *, equal_until_slip):
    onsets = old["first_slip"]
    require(shear["first_slip"] == onsets, "different slip onsets")
    first, last = min(onsets), max(onsets)
    result = {}
    for n in LEVELS:
        key = str(n)
        widths = shear["widths_times_N"][key]
        before = expand(old["widths_times_N"][key], n)
        after = expand(widths, n)
        counts = list(map(len, after))
        require(
            sum(counts) == trial["levels"][key]["stages"][1]["accepted"]
            and widths["counts"]
            == {
                "sticking": sum(counts[: first - 1]),
                "transition": sum(counts[first - 1 : last]),
                "sliding": sum(counts[last:]),
                "last_quarter": sum(counts[3 * GRID // 4 :]),
            },
            "different shear counts",
        )
        # The proposal follows an accepted path whose start was also sliding.
        # The first step after sample 188 may therefore still have the old width.
        tail = after[last][1:] + [w for row in after[last + 1 :] for w in row]
        require(
            (not equal_until_slip or before[:last] == after[:last])
            and max(tail) <= 0.5,
            "unexpected cap history",
        )
        result[key] = {
            "first_changed_interval": next(
                (i + 1 for i in range(GRID) if before[i] != after[i]), None
            ),
            "first_width_after_slip": after[last][0],
            "largest_subsequent_width": max(tail),
        }
    return result


def check_shear(shear, trial):
    require(tuple(shear["metrics"]) == KEYS, "missing shear metrics")
    for metric, entry in shear["metrics"].items():
        gap = trial["fields"][metric]["by_stage"]["shear"]
        coarse, fine = (gap[k + "_norm"] ** 2 for k in ("coarse", "fine"))
        total = entry["total"]
        scale = coarse + fine
        windows = entry["windows"]
        require(
            total == entry["numerator"] / 2 ** entry["denominator_power"]
            and abs(total - (fine - coarse)) <= 1e-12 * scale
            and abs(
                total
                - math.fsum(
                    windows[z]["observed"]
                    for z in ("sticking", "transition", "sliding")
                )
            )
            <= 1e-12 * scale,
            "different shear balance",
        )
        for window in windows.values():
            parts = math.fsum(
                window[k] for k in ("carried", "interaction", "increments")
            )
            require(
                abs(window["observed"] - parts) <= 1e-12 * scale,
                "different shear terms",
            )


def validate(report):
    base, floor = references()
    old = parent()["build"]
    build = report["build"]
    require(
        report["sources"] == SOURCES
        and tuple(report["cases"]) == MODES
        and build
        == {
            **old,
            "driver_sha256": DRIVER,
            "source_sha256": {**old["source_sha256"], **CHANGES},
        },
        "different experiment",
    )
    keys = list(map(str, LEVELS))
    require(list(report["shared"]) == keys, "missing comparisons")
    for mode, case in report["cases"].items():
        trial = case["trial"]
        require(
            list(case["floor"]) == keys and list(trial["levels"]) == keys,
            "missing levels",
        )
        for n in LEVELS:
            key = str(n)
            row = trial["levels"][key]
            verify_level(row)
            receipt = row["receipt"]
            require(
                receipt["level"] == n
                and receipt["driver_sha256"] == DRIVER
                and receipt["input.json"] == input_hash(configuration(n, mode)),
                "wrong sliding input",
            )
            before = floor["levels"][key]
            check = case["floor"][key]
            require(
                row["stages"][0] == before["stages"][0]
                and check["common_prefix"] == GRID
                and check["work_sha256"]
                == report["cases"]["uniform"]["floor"][key]["work_sha256"]
                and check["accepted"] == row["stages"][0]["accepted"]
                and check["extra_attempts"] == row["attempts"] - before["attempts"]
                and check["extra_accepted"] == row["accepted"] - before["accepted"],
                "different floor comparison",
            )
            start = row["stages"][:4]
            shared = report["shared"][key]
            require(
                start
                == report["cases"]["uniform"]["trial"]["levels"][key]["stages"][:4]
                and shared["common_prefix"] == min(4 * GRID, row["fields"]["count"])
                and shared["accepted"] == sum(s["accepted"] for s in start),
                "different recontact prefix",
            )
        require(case["gate"] == decision(base, trial), "wrong decision")
    trials = [c["trial"] for c in report["cases"].values()]
    complete = all("verdict" in t for t in trials)
    require(
        complete == ("shear" in report) == ("limits" in report),
        "premature shear analysis",
    )
    if complete:
        for trial in trials:
            check_shear(report["shear"], trial)
            require(
                report["limits"] == limits(report["shear"], trial),
                "different cap check",
            )


def measure(previous, root, driver, levels=LEVELS):
    full = tuple(levels) == LEVELS
    require(full or len(levels) == 1, "need one or three levels")
    base, floor = references()
    build = solver(driver)
    require(
        build["driver_sha256"] == DRIVER
        and all(read(root / m / "build.json") == build for m in MODES),
        "different solver",
    )
    folders = {"floor": previous / "floor", **{m: root / m for m in MODES}}
    rows = {m: {} for m in folders}
    histories = {m: [] for m in folders}
    cases = {m: {"floor": {}} for m in MODES}
    report = {"sources": SOURCES, "build": build, "cases": cases, "shared": {}}
    for n in levels:
        if (root / "stop").exists():
            raise InterruptedError("stop before next level")
        key = str(n)
        paths = {m: p / key for m, p in folders.items()}
        old = inspect_level(paths["floor"], n, "floor", parent()["build"])
        saved = floor["levels"][key]
        require(all(saved[k] == v for k, v in old[0].items()), "different floor level")
        rows["floor"][key] = saved
        histories["floor"].append(old[1])
        for mode in MODES:
            new = inspect(paths[mode], n, mode, build)
            rows[mode][key] = new[0]
            histories[mode].append(new[1])
            cases[mode]["floor"][key] = comparison(
                old, new, [paths["floor"], paths[mode]]
            )
        report["shared"][key] = {
            **prefix(
                *(rows[m][key] for m in MODES), [paths[m] for m in MODES], split=4
            ),
            **fields(*(histories[m][-1] for m in MODES), split=4),
        }
    require(solver(driver) == build, "build changed during comparison")
    if full:
        require(
            evaluate(rows["floor"], histories["floor"]) == floor,
            "different floor scores",
        )
    for mode, case in cases.items():
        trial = evaluate(rows[mode], histories[mode])
        case["trial"] = trial
        if full:
            case["gate"] = decision(base, trial)
        else:
            require(
                "verdict" not in trial and trial["passed"] is not True,
                "premature verdict",
            )
    if full:
        if all("verdict" in c["trial"] for c in cases.values()):
            for mode in MODES:
                trial = cases[mode]["trial"]
                result = analyze(
                    histories[mode], trial, [folders[mode] / str(n) for n in levels]
                )
                require(report.setdefault("shear", result) == result, "different shear")
            report["limits"] = limits(report["shear"], cases["uniform"]["trial"])
        validate(report)
    return report


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("previous", "root", "driver"):
        parser.add_argument(name, type=Path)
    parser.add_argument("--level", type=int, choices=LEVELS)
    parser.add_argument("--output", type=Path, default=OUT)
    parser.add_argument("--check", action="store_true")
    args = parser.parse_args()
    if args.level and args.output.resolve() == OUT.resolve():
        parser.error("single levels require a separate output path")
    report = measure(
        args.previous, args.root, args.driver, (args.level,) if args.level else LEVELS
    )
    if args.check:
        require(report == read(args.output), "changed report")
    else:
        save(args.output, report)
    for m, case in report["cases"].items():
        t = case["trial"]
        for n, row in t["levels"].items():
            print(
                m,
                n,
                row["complete"],
                row["attempts"],
                row["accepted"],
                row["reassembly"]["maxima"]["force_residual_ratio"],
                case["floor"][n]["first_difference"],
            )
        if not args.level:
            print(
                m, t.get("verdict"), case["gate"]["smaller"], case["gate"]["candidate"]
            )
