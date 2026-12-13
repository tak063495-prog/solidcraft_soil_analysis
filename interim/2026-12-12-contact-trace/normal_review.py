"""Collect the three C-02 distance screens and the independent normal correction."""

import argparse
import csv
import json
from pathlib import Path

import numpy as np
from normal_ball import HASHES, HERE, digest


def build(cache):
    paths = [
        HERE / name
        for name in (
            "normal-distance.json",
            "normal-ball.json",
            "normal-ball-depth7.json",
            "normal-correct.json",
        )
    ]
    original, a, b, correction = [json.loads(p.read_bytes()) for p in paths]
    if (
        a["depth"] != 6
        or b["depth"] != 7
        or not a["distance_sha256"] == b["distance_sha256"] == digest(paths[0])
        or not correction["frozen_original_tangential_forces"]
        or correction["friction_rebalanced"]
    ):
        raise ValueError("different comparison")
    with (HERE / "normal-load.csv").open(encoding="utf8") as stream:
        stages = {
            (r["side"], int(r["step"])): r["stage"] for r in csv.DictReader(stream)
        }
    rows = []
    for side in HASHES:
        summary = correction["sides"][side]
        path = cache / (side + ".npz")
        if (
            summary["ball_sha256"] != digest(paths[1])
            or summary["corrections_sha256"] != digest(path)
            or summary["source_sha256"]
            != original["sides"][side]["42560"]["kinematics_sha256"]
        ):
            raise ValueError("different correction")
        with np.load(path, allow_pickle=False) as archive:
            move = archive["displacement_nm"]
            count = archive["steps"]
            error = archive["bounds_nm"][:, 1]
        if (
            error.max() != summary["max_corrected_upper_nm"]
            or error.max() > correction["trial_radius_nm"]
            or np.bincount(count, minlength=7).tolist() != summary["update_counts"]
        ):
            raise ValueError("incomplete correction")
        steps = [step for s, step in stages if s == side]
        if len(steps) != 182 or steps != sorted(steps):
            raise ValueError("wrong partial states")
        levels = []
        for key in ("2660", "10640", "42560"):
            fine = b["sides"][side][key]
            coarse = a["sides"][side][key]
            base = np.array(original["sides"][side][key]["lower_nm"])
            for depth in [coarse, fine]:
                if [r[0] for r in depth["rows"]] != steps:
                    raise ValueError("different steps")
                for i, wide, x, y, total in depth["rows"]:
                    if (
                        base[i - 1] != wide
                        or total != max(wide, x[0], y[0])
                        or x[0] > 20
                        or y[0] > 200
                    ):
                        raise ValueError("unclipped local estimate")
            low = np.array([r[-1] for r in fine["rows"]])
            if (low > 10).sum() != fine["summary"]["outside"] or np.any(
                low < np.array([r[-1] for r in coarse["rows"]])
            ):
                raise ValueError("outside count or depth comparison changed")
            levels.append(low)
        if np.any(levels[-1] > move[np.array(steps) - 1] + error[np.array(steps) - 1]):
            raise ValueError("lower bound exceeds fixed shear comparison")
        for i, step in enumerate(steps):
            rows.append(
                [
                    side,
                    stages[side, step],
                    step,
                    *[float(v[i]) for v in levels],
                    float(move[step - 1]),
                    float(error[step - 1]),
                    int(count[step - 1]),
                ]
            )
    return rows


def render(rows):
    template = (HERE / "normal-review-template.html").read_text(encoding="utf8")
    payload = json.dumps(rows, separators=(",", ":"), allow_nan=False).replace(
        "<", "\\u003c"
    )
    if template.count("__HISTORY__") != 1:
        raise ValueError("invalid template")
    return template.replace("__HISTORY__", payload).encode()


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("cache", type=Path)
    cli.add_argument("output", type=Path)
    cli.add_argument("--check", action="store_true")
    args = cli.parse_args()
    data = render(build(args.cache))
    if args.check:
        if args.output.read_bytes() != data:
            raise ValueError("changed report")
    else:
        with args.output.open("xb") as file:
            file.write(data)
