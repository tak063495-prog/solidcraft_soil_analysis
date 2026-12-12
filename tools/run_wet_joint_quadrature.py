"""Solve one high-order wet-column case and measure both P8 reference differences.

This is a fixed 12-element P4/N512 verification problem, not a general solver
configuration. Use --refined to add both 10,640-point solves without dropping the original gates.
Use --all-references for both signs at 2,660, 10,640 and 42,560 points.
The optional replay path checks an existing run without solving.
"""

import argparse
import json
import os
import subprocess
import sys
from pathlib import Path

import wet_contact_rules as rules
from compare_wet_joint_quadrature import (
    LIMIT,
    SINGLE_ORDERS,
    ROOT,
    SHIFT_SHA,
    arrays,
    check_material,
    compare,
    raw_inputs,
    read_level,
    references,
    sha,
    validate_fields,
)

STUDY = ROOT / "interim/2026-12-12-contact-order"


REFINED = ROOT / "interim/2026-12-12-contact-refinement"
REFINED_SHA = {
    "plus": "3cde96861394fa6775596810f5d66e6b0f4587a9e7fe9d72e458846d8923df6e",
    "minus": "8f6f6c3d21b3a5fc5aa7054c76d12778e7a092c360736aea12c08aa0c863b4f4",
}


SECOND_SHA = {
    "plus": "a78954aff15c94dcb59709be1be4a2094a58b92ed530d5bc01315daf222f31de",
    "minus": "24d8a73f871ecfbcf9630016c61c78459226811211c329609ceaecf5dce71782",
}


def refined_references(base, *, second=False):
    folder, hashes = (
        (REFINED / "second", SECOND_SHA) if second else (REFINED, REFINED_SHA)
    )
    fields = {
        key: arrays(folder / key / "principal.npz", digest)
        for key, digest in hashes.items()
    }
    for item in fields.values():
        validate_fields(item, base)
    return fields


def extra_checks(result, data, refs, *, second=False):
    comparisons = {key: compare(data, fields) for key, fields in refs.items()}
    if set(comparisons) != set(REFINED_SHA):
        raise ValueError("both refined references required")
    if second:
        return {
            **result,
            "schema": "wet-joint-single-order/3",
            "second_reference_sha256": SECOND_SHA,
            "second_comparisons": comparisons,
            "all_six_within": result["all_four_within"]
            and all(item["both_within"] for item in comparisons.values()),
        }
    return {
        **result,
        "schema": "wet-joint-single-order/2",
        "refined_reference_sha256": REFINED_SHA,
        "refined_comparisons": comparisons,
        "all_four_within": result["both_shifts_within"]
        and all(item["both_within"] for item in comparisons.values()),
    }


def measure(
    folder, solver, order, *, refined=False, rule="duffy", all_references=False
):
    if type(order) is not int or order not in SINGLE_ORDERS:
        raise ValueError("unsupported contact quadrature order")
    base, clock, refs = references()
    meta, data = read_level(folder, order, clock, base, rule=rule)
    raw_inputs(folder, order, meta, solver)
    replay = json.loads((folder / f"q{order}" / "material.json").read_text())
    check_material(replay, meta)
    return summarize(
        meta, data, base, refs, refined=refined, all_references=all_references
    )


def summarize(meta, data, base, refs, *, refined=False, all_references=False):
    """Compare a checked history with all requested pairs of reference fields."""
    if set(refs) != set(SHIFT_SHA):
        raise ValueError("both original references required")
    order = meta["active_face_order"]
    rule = meta.get("contact_rule", "duffy")
    results = {key: compare(data, fields) for key, fields in refs.items()}
    result = {
        "schema": "wet-joint-single-order/1",
        "order": order,
        "active_points": meta["active_points"],
        "reference_sha256": SHIFT_SHA,
        "threshold": LIMIT,
        "anchors": meta["anchors"],
        "accepted": meta["accepted"],
        "solver_sha256": meta["solver_sha256"],
        "steps_sha256": meta["steps_sha256"],
        "principal_sha256": meta["principal_sha256"],
        "increments_sha256": meta["increments_sha256"],
        "comparisons": results,
        "both_shifts_within": all(x["both_within"] for x in results.values()),
        "full_history_relative_upper": None,
        "continuum_certified": False,
    }
    if rule != "duffy":
        result["contact_rule"] = rule
    if refined or all_references:
        result = extra_checks(result, data, refined_references(base))
    if all_references:
        result = extra_checks(
            result, data, refined_references(base, second=True), second=True
        )
    return result


def solve(folder, solver, order, *, refined=False, rule="duffy", all_references=False):
    if not __debug__ or sys.flags.optimize or os.environ.get("PYTHONOPTIMIZE"):
        raise ValueError("requires Python assertions")
    if type(order) is not int or order not in SINGLE_ORDERS:
        raise ValueError("unsupported order")
    rules.points(order, rule)
    base, _, _ = references()
    if refined or all_references:
        refined_references(base)
    if all_references:
        refined_references(base, second=True)
    before = sha(solver)
    folder.mkdir(parents=True, exist_ok=False)
    env = dict(
        os.environ,
        OPENBLAS_NUM_THREADS="1",
        MKL_NUM_THREADS="1",
        OMP_NUM_THREADS="1",
        PYTHONUTF8="1",
    )
    for script, args in [
        ("run.py", [solver, folder, str(order)]),
        ("audit_material.py", [folder, solver, str(order)]),
    ]:
        subprocess.run(
            [sys.executable, STUDY / script, *args, "--rule", rule], env=env, check=True
        )
    if sha(solver) != before:
        raise ValueError("solver changed")
    result = measure(
        folder, solver, order, refined=refined, rule=rule, all_references=all_references
    )
    with (folder / "summary.json").open("x", newline="\n") as f:
        print(json.dumps(result, indent=2, allow_nan=False), file=f)
    return result


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("solver", type=Path, help="release soil-fem-3d binary")
    parser.add_argument(
        "folder",
        type=Path,
        help="fresh output directory, or an existing run with --check",
    )
    parser.add_argument("--order", type=int, choices=SINGLE_ORDERS, default=16)
    parser.add_argument(
        "--check",
        action="store_true",
        help="read existing raw steps, digests and material audit without writing",
    )
    parser.add_argument(
        "--refined",
        action="store_true",
        help="also require both 10,640-point comparisons to pass",
    )
    parser.add_argument(
        "--all-references",
        action="store_true",
        help="require all six comparisons, including both 42,560-point histories",
    )
    parser.add_argument(
        "--rule",
        choices=rules.RULES,
        default="duffy",
        help="active trace only: input order, cyclic rotation, or symmetric union",
    )
    args = parser.parse_args()
    action = measure if args.check else solve
    result = action(
        args.folder.resolve(),
        args.solver.resolve(),
        args.order,
        refined=args.refined,
        rule=args.rule,
        all_references=args.all_references,
    )
    if args.rule != "duffy":
        print(f"Active trace: {args.rule}, {result['active_points']} points")
    for sign, d in result["comparisons"].items():
        print(
            f"Q{args.order} {sign}: slip {d['slip']['relative']:.6%}, integral {d['own_active_signed_integral']['relative']:.6%}"
        )
    if args.refined or args.all_references:
        for sign, d in result["refined_comparisons"].items():
            print(
                f"Q{args.order} refined {sign}: slip {d['slip']['relative']:.6%}, integral {d['own_active_signed_integral']['relative']:.6%}"
            )
        if args.all_references:
            for sign, d in result["second_comparisons"].items():
                print(
                    f"Q{args.order} second {sign}: slip {d['slip']['relative']:.6%}, integral {d['own_active_signed_integral']['relative']:.6%}"
                )
            print("All six finite comparisons. Continuum bound unavailable.")
            return 0 if result["all_six_within"] else 1
        print("Original and refined finite comparisons. Continuum bound unavailable.")
        return 0 if result["all_four_within"] else 1
    print("P8 two-shift comparison only. Continuum bound unavailable.")
    return 0 if result["both_shifts_within"] else 1


if __name__ == "__main__":
    try:
        raise SystemExit(main())
    except (ValueError, OSError, KeyError, subprocess.CalledProcessError) as exc:
        print(f"wet-joint study incomplete: {exc}", file=sys.stderr)
        raise SystemExit(2)
