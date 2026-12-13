"""Continue a conditional closed-face enclosure past the first radial failure."""

import argparse
import hashlib
import json
import math
from collections import Counter
from pathlib import Path

import numpy as np
from directional import run
from verify_directional import check, load_report

HERE = Path(__file__).resolve().parent
CASES = ("minus", "plus-860")


def verdict(row):
    if row["upper_nm"] < 10:
        return "inside"
    return "outside" if row["lower_nm"] > 10 else "unresolved"


def same_values(old, new):
    assert len(new) >= len(old)
    for a, b in zip(old, new[: len(old)], strict=True):
        assert a.keys() == b.keys()
        for key in a:
            assert math.isclose(a[key], b[key], rel_tol=1e-10, abs_tol=1e-24), (
                key,
                a[key],
                b[key],
            )


def reference(label):
    if not __debug__ or label not in CASES:
        raise ValueError("expected checked closed-face scenario")
    base, source = load_report(HERE, label, force=True)
    assert check(base, source) == "outside" and source["kt"] > 0
    assert base["rows"][-1]["step"] == base["consecutive"] + 1
    return base, source


def digest(label):
    return hashlib.sha256((HERE / f"{label}-force.json").read_bytes()).hexdigest()


def summarize(rows, kt):
    states = Counter(verdict(r) for r in rows)
    return {
        "classification": dict(states),
        "inside_steps": [r["step"] for r in rows if verdict(r) == "inside"],
        "outside_steps": [r["step"] for r in rows if verdict(r) == "outside"],
        "unresolved_steps": [r["step"] for r in rows if verdict(r) == "unresolved"],
        "max_small_gain": max(r["small_gain"] for r in rows),
        "max_local_nm": max(r["local_radius_m"] for r in rows) * 1e9,
        "max_slip_history_to_center_l2_m2": max(r["history"] for r in rows) / kt,
        "max_signed_upper_nm": max(r["upper_nm"] for r in rows),
    }


def verify(report):
    label = report["case"]
    base, source = reference(label)
    assert report["reference_sha256"] == digest(label)
    assert (
        report["consecutive"] == base["consecutive"]
        and report["first_failure"] == base["rows"][-1]["step"]
    )
    assert (
        report["last_local_step"] == source["stop"]
        and report["full_history_relative_upper"] is None
    )
    assert report["threshold"] == base["threshold"] and report["total"] == base["total"]
    assert report["passed"] is False and report["sign"] == source["sign"]
    rows = report["new_rows"]
    extra = report["new_tail"]
    assert len(rows) == len(extra) == source["stop"] - report["first_failure"] > 0
    with np.load(HERE / f"{label}-hinge.npz", allow_pickle=False) as cache:
        for i, old in enumerate(extra, len(base["rows"])):
            assert old["step"] == source["start"] + i
            assert (
                old["shift_m"] == cache["shifts"][i]
                and old["nominal_error_m"] == cache["errors"][i]
            )
            assert old["guard_m"] >= 1.01 * cache["guards"][i]
            assert math.isclose(
                old["action_m"], np.linalg.norm(cache["actions"][i]), rel_tol=1e-12
            )
    full = dict(base, rows=base["rows"] + rows, tail=base["tail"] + extra)
    assert check(full, source, follow_local=True) == base["consecutive"]
    assert report["summary"] == summarize(rows, source["kt"])
    return full["rows"]


def compute(label):
    base, source = reference(label)
    path = HERE / f"{label}-hinge.json"
    rows, tail, last = run(
        path, path.with_suffix(".npz"), force=True, follow_local=True
    )
    same_values(base["rows"], rows)
    same_values(base["tail"], tail)
    assert last == base["consecutive"]
    extra = rows[len(base["rows"]) :]
    result = {
        "case": label,
        "reference_sha256": digest(label),
        "sign": source["sign"],
        "consecutive": last,
        "first_failure": last + 1,
        "last_local_step": source["stop"],
        "total": base["total"],
        "threshold": base["threshold"],
        "passed": False,
        "full_history_relative_upper": None,
        "summary": summarize(extra, source["kt"]),
        "new_rows": extra,
        "new_tail": tail[len(base["tail"]) :],
    }
    # Apply strict JSON number checks to the representation read by downstream tools.
    result = json.loads(json.dumps(result, allow_nan=False))
    verify(result)
    return result


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("case", choices=CASES)
    p.add_argument("output", type=Path)
    p.add_argument("--check", action="store_true")
    args = p.parse_args()
    if args.check:
        data = json.loads(args.output.read_bytes())
        if data["case"] != args.case:
            raise ValueError("case mismatch")
        verify(data)
    else:
        data = compute(args.case)
        with args.output.open("x", encoding="utf8", newline="\n") as stream:
            print(json.dumps(data, indent=2, allow_nan=False), file=stream)
    print(args.case, data["summary"])
