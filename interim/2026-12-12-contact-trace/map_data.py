"""Export a single offline view of the corrected P4 interface and its probe sets."""

import argparse
import json
from pathlib import Path

import numpy as np
from local_history import CASES, HERE, verify
from pair_distance import P8
from resultant import digest
from trace_bound import chain

TEMPLATE = HERE / "map-template.html.in"


def build():
    if not __debug__:
        raise ValueError("assertions required")
    root = {}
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
        with np.load(HERE / f"{label}-hinge.npz", allow_pickle=False) as saved:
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
        for i, (row, support, linear) in enumerate(
            zip(cert, passive["support"], result["rows"], strict=True)
        ):
            assert row["step"] == support["step"] == linear["step"]
            frames.append(
                {
                    "step": row["step"],
                    "jump": [x[i].tolist() for x in jumps],
                    "radius": row["local_radius_m"],
                    "lower": linear["magnitude_min_m3"] * 1e9,
                    "upper": linear["magnitude_max_m3"] * 1e9,
                    "pmin": support["positive_min"],
                    "pmax": support["positive_max"],
                    "distance": [row["lower_nm"], row["upper_nm"]],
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


def render():
    template = TEMPLATE.read_text(encoding="utf8")
    assert template.count("__DATA__") == 1
    return template.replace("__DATA__", build())


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("output", type=Path)
    args = p.parse_args()
    content = render()
    with args.output.open("x", encoding="utf8", newline="\n") as f:
        f.write(content)
