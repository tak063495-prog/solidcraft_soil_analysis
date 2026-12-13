"""Compare clipped quartic integration with both archived pressure envelopes."""

import argparse
import csv
import json
from pathlib import Path

import numpy as np
from opening_history import HASHES, NAMES, geometry, replay, table
from pressure_center import distance
from pressure_clip import DEPTH, ROUND_M, clipped_bounds
from pressure_resolution import HERE, intersection, rectangle, width


def read_rows(name):
    with (HERE / name).open(newline="", encoding="utf8") as f:
        return list(csv.DictReader(f))


def sample(entry, row, coeff, kn):
    assert all(
        row[k] == entry[k]
        for k in ("side", "step", "stage", "anchor", "contact_min_kn", "contact_max_kn")
    )
    old = rectangle(row)
    assert width(old) == float(row["joint_diagonal_m"])
    a, b = clipped_bounds(coeff, DEPTH - 2)
    f, current = clipped_bounds(coeff)
    if b is None or current is None:
        raise ValueError("missing lower force")
    low, high = kn * f
    base = np.array([float(row["contact_min_kn"]), float(row["contact_max_kn"])])
    overlap = np.vstack((base, a * kn, f * kn))
    if max(overlap[:, 0]) > min(overlap[:, 1]) or not (high >= low > 0):
        raise ValueError("inconsistent normal force")
    best = intersection(old, current)
    intersection(best, b)
    q6low = q6high = None
    if entry["q6_x_m"]:
        q = np.array([float(entry[k]) for k in ("q6_x_m", "q6_y_m")])
        q6low, q6high = distance(best, q)
        assert q6low >= float(row["q6_distance_min_m"]) - 1e-14
        assert q6high <= float(row["q6_distance_max_m"]) + 1e-14
    return {
        "side": row["side"],
        "step": int(row["step"]),
        "stage": row["stage"],
        "anchor": row["anchor"] == "True",
        "contact_min_kn": low,
        "contact_max_kn": high,
        "previous_width_kn": base[1] - base[0],
        "clipped_width_kn": high - low,
        "previous_diagonal_m": width(old),
        "depth8_diagonal_m": width(b),
        "depth10_diagonal_m": width(current),
        "joint_diagonal_m": width(best),
        "x_min_m": best[0, 0],
        "x_max_m": best[0, 1],
        "y_min_m": best[1, 0],
        "y_max_m": best[1, 1],
        "q6_distance_min_m": q6low,
        "q6_distance_max_m": q6high,
    }


def summary(rows):
    def peak(key):
        item = max((r for r in rows if r[key] is not None), key=lambda r: r[key])
        return {"step": item["step"], "value": item[key]}

    return {
        "partial": len(rows),
        "q6_comparable": sum(r["q6_distance_min_m"] is not None for r in rows),
        "smaller": {
            k: sum(r[k] < r["previous_diagonal_m"] for r in rows)
            for k in ("depth8_diagonal_m", "depth10_diagonal_m", "joint_diagonal_m")
        }
        | {
            "clipped_width_kn": int(
                sum(r["clipped_width_kn"] < r["previous_width_kn"] for r in rows)
            )
        },
        "maximum": {
            k: peak(k)
            for k in (
                "previous_diagonal_m",
                "depth8_diagonal_m",
                "depth10_diagonal_m",
                "joint_diagonal_m",
                "previous_width_kn",
                "clipped_width_kn",
                "q6_distance_min_m",
                "q6_distance_max_m",
            )
        },
    }


def render():
    if not __debug__:
        raise ValueError("enable archived data checks")
    reference = json.loads((HERE / "pressure-center.json").read_bytes())
    previous = read_rows("pressure-resolution.csv")
    original = read_rows("pressure-center.csv")
    assert len(previous) == len(original) == 364
    assert reference["depth"] == DEPTH == 10 and reference["round_m"] == ROUND_M
    result = {"depths": [8, 10], "round_m": ROUND_M}
    g = geometry()
    rows = []
    for side in HASHES:
        source = reference[side]
        hashes, clock, coeff, normal, error, kn = replay(side, g)
        assert hashes == source["inputs"] and error == source["max_trace_error_m"]
        assert len(clock) == source["accepted"]
        loads = np.maximum(-normal, 0) * g.area
        total = loads.sum(axis=1)
        moments = loads @ g.positions[:, :2]
        samples = []
        for entry, row in zip(original, previous, strict=True):
            if entry["side"] != side:
                continue
            i = int(entry["step"]) - 1
            assert 0 <= i < len(clock) and NAMES[int(clock[i, 0])] == entry["stage"]
            assert clock[i, 1] == float(entry["progress"])
            assert kn * total[i] == float(entry["q6_contact_kn"])
            if total[i]:
                assert list(moments[i] / total[i]) == [
                    float(entry[k]) for k in ("q6_x_m", "q6_y_m")
                ]
            else:
                assert not entry["q6_x_m"] and not entry["q6_y_m"]
            samples.append(sample(entry, row, -coeff[i], kn))
        assert len(samples) == len({r["step"] for r in samples}) == source["partial"]
        result[side] = summary(samples)
        rows.extend(samples)
    assert len(rows) == len(original)
    return result, rows


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("output", type=Path)
    cli.add_argument("--check", action="store_true")
    args = cli.parse_args()
    report, rows = render()
    data = {
        ".json": json.dumps(report, indent=2, allow_nan=False) + "\n",
        ".csv": table(rows, all_steps=True),
    }
    files = {args.output.with_suffix(k): v.encode() for k, v in data.items()}
    if not args.check and any(p.exists() for p in files):
        raise ValueError("choose new output files")
    for path, raw in files.items():
        if args.check:
            if path.read_bytes() != raw:
                raise ValueError("changed " + path.name)
        else:
            with path.open("xb") as f:
                f.write(raw)
    print("checked" if args.check else "saved", len(rows))
