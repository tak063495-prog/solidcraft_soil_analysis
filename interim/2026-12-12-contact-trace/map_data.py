"""Export a single offline view of the corrected P4 interface and its probe sets."""

import argparse
import json
from pathlib import Path

import numpy as np
from local_history import CASES, HERE, verify
from pair_distance import P8
from resultant import digest
from slip_area import DEPTH
from trace_bound import chain

TEMPLATE = HERE / "map-template.html.in"


def build():
    if not __debug__:
        raise ValueError("assertions required")
    root = {}
    areas = json.loads((HERE / "slip-area.json").read_bytes())
    radial = json.loads((HERE / "radial-guard.json").read_bytes())
    for label in CASES:
        side = label.split("-")[0]
        records = HERE / f"{label}-local.json"
        cert = verify(json.loads(records.read_bytes()))
        work = HERE / f"{label}-resultant.json"
        passive = json.loads((HERE / f"{label}-passive.json").read_bytes())
        assert passive["local_sha256"] == digest(records) and passive[
            "resultant_sha256"
        ] == digest(work)
        result = json.loads(work.read_bytes())
        assert result["local_sha256"] == digest(records) and result["references"][
            "native"
        ] == digest(P8 / "native-active.npz")
        cache = HERE / f"{label}-hinge.npz"
        band = areas[label]
        guard = radial[label]
        assert band["case"] == guard["case"] == label
        assert band["local_sha256"] == guard["reference_sha256"] == digest(records)
        assert band["cache_sha256"] == guard["cache_sha256"] == digest(cache)
        assert band["depth"] == DEPTH and band["total_units_per_m2"] == 2 * 4**DEPTH
        by_step = {r["step"]: r for r in guard["rows"]}
        assert list(by_step) == list(
            range(guard["first_failure"], cert[-1]["step"] + 1)
        )
        with np.load(cache, allow_pickle=False) as saved:
            u = saved["u"].reshape(len(cert), -1, 3)
        mesh, red, _, law, _ = chain.face.setup(side)
        g = red[0].g
        assert (
            law["friction_coefficient"]
            * law["normal_stiffness_kpa_m"]
            / law["tangential_stiffness_kpa_m"]
            == 1.5
        )
        assert len(mesh) == 2
        jumps = []
        for j, (ids, _, _, sign, _, _) in enumerate(mesh):
            assert sign == 1
            xy = g.nodes[ids[0], :2]
            np.testing.assert_array_equal(xy, g.nodes[ids[1], :2])
            corners = np.array([[0.0, 0.0], [j, 1 - j], [1.0, 1.0]])
            np.testing.assert_array_equal(
                xy, np.array(chain.face.base.prev.ALPHA) @ corners / 4
            )
            jumps.append(u[:, ids[1]] - u[:, ids[0]])
        frames = []
        for i, (row, support, linear, area) in enumerate(
            zip(cert, passive["support"], result["rows"], band["rows"], strict=True)
        ):
            assert row["step"] == support["step"] == linear["step"] == area["step"]
            distance = by_step.get(row["step"], row)
            assert distance.get("old_lower_nm", row["lower_nm"]) == row["lower_nm"]
            assert (
                row["lower_nm"]
                <= distance["lower_nm"]
                <= row["upper_nm"]
                == distance["upper_nm"]
            )
            assert 0 <= area["lower"] <= area["upper"] <= band["total_units_per_m2"]
            assert 0 <= area["midpoint_min_m"] <= area["midpoint_max_m"] < 0.01
            frames.append(
                {
                    "step": row["step"],
                    "jump": [x[i].tolist() for x in jumps],
                    "radius": row["local_radius_m"],
                    "lower": linear["magnitude_min_m3"] * 1e9,
                    "upper": linear["magnitude_max_m3"] * 1e9,
                    "pmin": support["positive_min"],
                    "pmax": support["positive_max"],
                    "distance": [distance["lower_nm"], row["upper_nm"]],
                    "footprint": [
                        100 * area[k] / band["total_units_per_m2"]
                        for k in ("lower", "upper")
                    ],
                    "midpoint": [
                        1e6 * area[k] for k in ("midpoint_min_m", "midpoint_max_m")
                    ],
                }
            )
        if "Q6" in root:
            np.testing.assert_array_equal(root["Q6"], g.positions[:, :2])
        root["Q6"] = g.positions[:, :2].tolist()
        root[side] = frames
    with np.load(P8 / "native-active.npz", allow_pickle=False) as active:
        root["Q10"] = active["position"][:, :2].tolist()
    root["alpha"] = chain.face.base.prev.ALPHA
    assert len(root["Q6"]) == 72 and len(root["Q10"]) == 200
    return json.dumps(root, separators=(",", ":"), allow_nan=False)


def display_data():
    # Numerical probes use build() before these reports are available.
    from budget_rule import verify_budget
    from common_mesh import verify_saved

    data = json.loads(build())
    common = verify_saved()
    reduced = verify_budget()
    shared = HERE / "shared-jump.json"
    assert (
        digest(shared)
        == "e280b756703272fe69f1568ef77ca2f17c231ddead55a070a2c9ba386d8ae15d"
    )
    first = json.loads(shared.read_bytes())
    for case, report in common.items():
        small = reduced["series"][case]
        for frame, record, sparse in zip(
            data[case.split("-")[0]], report["rows"], small["rows"], strict=True
        ):
            assert frame["step"] == record["step"] == sparse["step"]
            frame["mesh"] = dict(record, points=report["mesh"]["points"])
            frame["budget"] = dict(sparse, points=reduced["mesh"]["points"])
            if frame["step"] == 830:
                frame["front"] = first["cases"][case]["rules"]
    source = HERE / "spatial.json"
    fixed = json.loads(source.read_bytes())
    moving = json.loads((HERE / "sliding-frame.json").read_bytes())
    assert moving["spatial_sha256"] == digest(source)
    for name, value in fixed["sources_sha256"].items():
        assert value == digest(HERE / name)
    assert fixed["relative_threshold"] == 0.001
    for report in fixed, moving:
        assert (
            report["passed"] is False and report["full_history_relative_upper"] is None
        )
    frames = [(case, f) for case in CASES for f in data[case.split("-")[0]]]
    for (case, f), a, b in zip(frames, fixed["rows"], moving["rows"], strict=True):
        assert case == a["case"] == b["case"] and f["step"] == a["step"] == b["step"]
        assert (
            tuple(a["rules"])
            == tuple(b["rules"])
            == ("Q6", "Q10", "Q16", "D4", "D6", "D8")
        )
        rules = {}
        for key, record in a["rules"].items():
            x, y, z = (
                record["frozen_max"],
                record["path_max"],
                b["rules"][key]["path_max"],
            )
            if f["step"] == 829:
                assert x is y is z is None
            else:
                assert 0 <= x <= z <= y
            rules[key] = [record["points"], x, y, z]
        f["rules"] = rules
    return json.dumps(data, separators=(",", ":"), allow_nan=False)


def render():
    template = TEMPLATE.read_text(encoding="utf8")
    assert template.count("__DATA__") == 1
    return template.replace("__DATA__", display_data())


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("output", type=Path)
    args = p.parse_args()
    content = render()
    with args.output.open("x", encoding="utf8", newline="\n") as f:
        f.write(content)
