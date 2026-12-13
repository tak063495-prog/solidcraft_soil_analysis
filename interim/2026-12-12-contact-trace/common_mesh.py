"""One spatial partition per side over all locally enclosed C-02 slip steps."""

import argparse
import json
from pathlib import Path

import map_data
import numpy as np
from coefficient_gap import PAD
from late_slip import integrate
from onset import SLIDING, SPATIAL, controls
from shared_jump import ONSET
from slip_area import CASES, HERE, ROUND_M, digest
from spatial import LIMIT

HEURISTIC = 0.0002
AREA = "693407cd62bd0028dd5214b4243ee2d63a2430bfcfa0c77c44828dc04eef7735"


def plan(frames):
    # These thresholds select a mesh only. The accumulated error and
    # denominator are recomputed after refinement, including all capped leaves.
    levels = []
    tolerances = []
    for frame in frames:
        step = frame["step"]
        if step == 829:
            assert frame["lower"] == 0 and frame["footprint"] == [0.0, 0.0]
            levels.append(13)
            tolerances.append(1e-12)
            continue
        lower = frame["lower"] * 1e-9
        footprint = frame["footprint"][1] / 100
        assert lower > 0 and 0 < footprint <= 1
        levels.append(13 if step <= 833 else 11 if step <= 838 else 9)
        tolerances.append(HEURISTIC * lower / footprint)
    return np.array(levels), np.array(tolerances)


def check_sources():
    controls()
    assert (
        digest(HERE / "slip-area.json") == AREA and digest(HERE / "onset.json") == ONSET
    )
    return json.loads((HERE / "onset.json").read_bytes())


def run(stop):
    onset = check_sources()
    series = json.loads(map_data.build())
    results = {}
    for case in CASES:
        frames = series[case.split("-")[0]]
        assert [r["step"] for r in frames] == list(
            range(829, 851) if case == "minus" else range(830, 861)
        )
        virtual = json.loads((HERE / f"{case}-resultant.json").read_bytes())["rows"]
        jumps = np.array([r["jump"] for r in frames])
        radii = np.array([r["radius"] for r in frames])
        levels, thresholds = plan(frames)
        sums, rule, mesh = integrate(
            jumps, radii, levels, len(frames), thresholds, stop
        )
        rows = []
        for i, (v, q, row, frame) in enumerate(
            zip(sums, rule, virtual, frames, strict=True)
        ):
            step = frame["step"]
            assert step == row["step"]
            baseline = row["optimized"]
            empty = np.all(v == 0)
            rounding = 0 if empty else ROUND_M
            radius = float((v[2] + v[3]) * PAD + rounding)
            err = float(2 * v[3] * PAD + rounding)
            assert np.linalg.norm(q - v[:2]) <= v[3] + rounding
            lower = float(
                max(
                    0,
                    np.linalg.norm(v[:2]) - radius,
                    np.linalg.norm(baseline["center_m3"]) - baseline["radius_m3"],
                )
            )
            assert (
                np.linalg.norm(v[:2] - baseline["center_m3"])
                <= radius + baseline["radius_m3"]
            )
            if step <= 833:
                before = next(
                    r["disk"]
                    for r in onset["rows"]
                    if r["case"] == case and r["step"] == step
                )
                assert (
                    np.linalg.norm(v[:2] - before["center_m3"])
                    <= before["radius_m3"] + radius
                )
            relative = err / lower if lower > 0 else None
            rows.append(
                {
                    "step": step,
                    "selection_depth": int(levels[i]),
                    "tolerance_m": float(thresholds[i]),
                    "center_m3": v[:2].tolist(),
                    "spread_m3": float(v[2]),
                    "gap_m3": float(v[3]),
                    "radius_m3": radius,
                    "duffy_m3": q.tolist(),
                    "lower_m3": lower,
                    "absolute_upper_m3": err,
                    "relative_upper": relative,
                    "inside_continuous_prefix": step
                    <= (848 if case == "minus" else 851),
                }
            )
        values = [r["relative_upper"] for r in rows if r["relative_upper"] is not None]
        print(
            case,
            mesh,
            len(values),
            sum(x <= LIMIT for x in values),
            max(values),
            flush=True,
        )
        results[case] = {"mesh": mesh, "rows": rows}
    return {
        "spatial_sha256": SPATIAL,
        "sliding_sha256": SLIDING,
        "onset_sha256": ONSET,
        "area_sha256": AREA,
        "selection_factor": HEURISTIC,
        "threshold": LIMIT,
        "series": results,
        "full_history_relative_upper": None,
        "passed": False,
    }


def verify_saved():
    """Verify archived controls and every displayed row without re-running the mesh."""
    check_sources()
    file = HERE / "common-mesh.json"
    assert (
        digest(file)
        == "b5092cb98556e77bf304c581530ca24dc533c534c3620a78df75699038a99667"
    )
    data = json.loads(file.read_bytes())
    assert data["threshold"] == LIMIT and data["selection_factor"] == HEURISTIC
    assert data["passed"] is False and data["full_history_relative_upper"] is None
    for key, expected in (
        ("spatial", SPATIAL),
        ("sliding", SLIDING),
        ("onset", ONSET),
        ("area", AREA),
    ):
        assert data[key + "_sha256"] == expected
    for case, start, end, last in (
        ("minus", 829, 850, 848),
        ("plus-860", 830, 860, 851),
    ):
        series = data["series"][case]
        mesh = series["mesh"]
        leaves = mesh["leaves"]
        assert (
            len(leaves) == 14
            and sum(n * 4 ** (13 - i) for i, n in enumerate(leaves)) == 2 * 4**13
        )
        assert 3 * mesh["patches"] + 2 == 4 * sum(leaves)
        assert (
            0 < mesh["points"] <= 9 * sum(leaves) and 0 <= mesh["omitted_area_m2"] < 1
        )
        ref = json.loads((HERE / f"{case}-resultant.json").read_bytes())["rows"]
        for step, r, source in zip(
            range(start, end + 1), series["rows"], ref, strict=True
        ):
            assert step == r["step"] == source["step"] and r[
                "inside_continuous_prefix"
            ] is (step <= last)
            if step == 829:
                assert (
                    r["relative_upper"] is None
                    and r["lower_m3"] == r["radius_m3"] == r["absolute_upper_m3"] == 0
                )
                assert r["center_m3"] == r["duffy_m3"] == [0.0, 0.0]
                continue
            center = np.array(r["center_m3"])
            refdisk = source["optimized"]
            assert (
                np.linalg.norm(center - refdisk["center_m3"])
                <= r["radius_m3"] + refdisk["radius_m3"]
            )
            assert 0 <= r["gap_m3"] <= r["radius_m3"] and r["spread_m3"] >= 0
            assert np.linalg.norm(center - r["duffy_m3"]) <= r["gap_m3"] + ROUND_M
            assert r["radius_m3"] == (r["spread_m3"] + r["gap_m3"]) * PAD + ROUND_M
            assert r["absolute_upper_m3"] == 2 * r["gap_m3"] * PAD + ROUND_M
            lower = max(
                np.linalg.norm(center) - r["radius_m3"],
                np.linalg.norm(refdisk["center_m3"]) - refdisk["radius_m3"],
            )
            assert lower > 0 and np.isclose(lower, r["lower_m3"], rtol=1e-14, atol=0)
            assert r["relative_upper"] == r["absolute_upper_m3"] / r["lower_m3"]
    return data["series"]


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("output", type=Path)
    cli.add_argument("--check", action="store_true")
    args = cli.parse_args()
    report = run(args.output.with_suffix(".stop"))
    if args.check:
        assert report == json.loads(args.output.read_bytes())
    else:
        with args.output.open("x", encoding="utf8", newline="\n") as f:
            print(json.dumps(report, indent=2, allow_nan=False), file=f)
