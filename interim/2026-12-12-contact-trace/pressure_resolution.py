"""Compare the two center bounds on the archived contacts, without a new solve."""

import argparse
import csv
import json
from pathlib import Path

import numpy as np
from normal_opening import DEPTH, ROUND_M
from opening_history import HASHES, NAMES, geometry, replay, table
from pressure_center import distance
from pressure_envelope import envelope

HERE = Path(__file__).parent


def width(rect):
    return float(np.hypot(*(rect[:, 1] - rect[:, 0])))


def intersection(a, b):
    lo = np.maximum(a[:, 0], b[:, 0])
    hi = np.minimum(a[:, 1], b[:, 1])
    if not np.isfinite([lo, hi]).all() or np.any(lo > hi):
        raise ValueError("disjoint position bounds")
    return np.column_stack((lo, hi))


def rectangle(row):
    return np.array(
        [[float(row[f"{axis}_{key}_m"]) for key in ("min", "max")] for axis in "xy"]
    )


def measure(row, patch):
    old = rectangle(row)
    coarse = envelope(-patch, DEPTH - 2)
    fine = envelope(-patch)
    if fine is None:
        raise ValueError("lost positive contact")
    box = intersection(old, fine)
    if coarse is not None:
        intersection(box, coarse)
    low, high = None, None
    if row["q6_x_m"]:
        q = np.array([float(row["q6_x_m"]), float(row["q6_y_m"])])
        low, high = distance(box, q)
        assert low >= float(row["distance_min_m"]) - 1e-14
        assert high <= float(row["distance_max_m"]) + 1e-14
    return {
        "side": row["side"],
        "step": int(row["step"]),
        "stage": row["stage"],
        "anchor": row["anchor"] == "True",
        "contact_min_kn": float(row["contact_min_kn"]),
        "contact_max_kn": float(row["contact_max_kn"]),
        "old_diagonal_m": width(old),
        "depth8_diagonal_m": width(coarse) if coarse is not None else None,
        "depth10_diagonal_m": width(fine),
        "joint_diagonal_m": width(box),
        "x_min_m": float(box[0, 0]),
        "x_max_m": float(box[0, 1]),
        "y_min_m": float(box[1, 0]),
        "y_max_m": float(box[1, 1]),
        "q6_distance_min_m": low,
        "q6_distance_max_m": high,
    }


def summary(rows):
    def largest(key):
        r = max((r for r in rows if r[key] is not None), key=lambda r: r[key])
        return {"step": r["step"], "value_m": r[key]}

    comparable = [r for r in rows if r["q6_distance_max_m"] is not None]
    return {
        "count": len(rows),
        "q6_comparable": len(comparable),
        "depth8_positive": sum(r["depth8_diagonal_m"] is not None for r in rows),
        "depth8_smaller_than_old": sum(
            r["depth8_diagonal_m"] is not None
            and r["depth8_diagonal_m"] < r["old_diagonal_m"]
            for r in rows
        ),
        "depth10_smaller_than_old": sum(
            r["depth10_diagonal_m"] < r["old_diagonal_m"] for r in rows
        ),
        "maximum": {
            name: largest(name)
            for name in (
                "old_diagonal_m",
                "depth8_diagonal_m",
                "depth10_diagonal_m",
                "joint_diagonal_m",
                "q6_distance_min_m",
                "q6_distance_max_m",
            )
        },
    }


def render():
    if not __debug__:
        raise ValueError("enable assertions")
    previous = json.loads((HERE / "pressure-center.json").read_bytes())
    assert previous["depth"] == DEPTH == 10 and previous["round_m"] == ROUND_M
    with (HERE / "pressure-center.csv").open(encoding="utf8", newline="") as f:
        originals = list(csv.DictReader(f))
    result = {"depths": [8, 10], "round_m": ROUND_M}
    rows = []
    g = geometry()
    for side in HASHES:
        hashes, clock, coeff, normal, error, kn = replay(side, g)
        report = previous[side]
        assert hashes == report["inputs"] and len(clock) == report["accepted"]
        assert error == report["max_trace_error_m"]
        force = np.maximum(-normal, 0) * g.area
        signed = force @ g.positions[:, :2]
        total = force.sum(axis=1)
        source = [r for r in originals if r["side"] == side]
        assert len(source) == len({int(r["step"]) for r in source}) == report["partial"]
        local = []
        for row in source:
            i = int(row["step"]) - 1
            assert 0 <= i < len(clock) and NAMES[int(clock[i, 0])] == row["stage"]
            assert clock[i, 1] == float(row["progress"])
            assert kn * total[i] == float(row["q6_contact_kn"])
            if total[i]:
                q = signed[i] / total[i]
                assert list(q) == [float(row["q6_x_m"]), float(row["q6_y_m"])]
            else:
                assert not row["q6_x_m"] and not row["q6_y_m"]
            local.append(measure(row, coeff[i]))
        result[side] = summary(local)
        assert (
            result[side]["maximum"]["old_diagonal_m"]["value_m"]
            == report["largest_box_diagonal_m"]
        )
        rows.extend(local)
    assert len(rows) == len(originals)
    return result, rows


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("output", type=Path)
    cli.add_argument("--check", action="store_true")
    args = cli.parse_args()
    report, samples = render()
    data = {
        ".csv": table(samples, all_steps=True),
        ".json": json.dumps(report, indent=2, allow_nan=False) + "\n",
    }
    files = {args.output.with_suffix(k): v.encode() for k, v in data.items()}
    if not args.check and any(p.exists() for p in files):
        raise ValueError("new output required")
    for path, payload in files.items():
        if args.check:
            if path.read_bytes() != payload:
                raise ValueError("changed " + str(path))
        else:
            with path.open("xb") as stream:
                stream.write(payload)
    print(report)
