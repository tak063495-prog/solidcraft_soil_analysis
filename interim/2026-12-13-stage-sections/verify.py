"""Compare every displayed point and volume average with the source solution."""

import argparse
import hashlib
import json
from pathlib import Path

import numpy as np


def verify(result, page):
    raw = result.read_bytes()
    doc = page.read_text(encoding="utf8")
    model = json.loads(
        doc.split('<script id="data" type="application/json">')[1].split("</script>")[0]
    )
    assert model["source"] == hashlib.sha256(raw).hexdigest()
    data = json.loads(raw)
    del raw
    assert model["mesh"] == data["provenance"]["mesh_sha256"]
    assert model["solver"] == data["provenance"]["solver_binary_sha256"]
    cells = np.array(model["cells"])
    groups = [[] for _ in cells]
    layout = data["integration_points"]
    for i, p in enumerate(layout):
        groups[p["element_index"]].append(i)
    active = inactive = nodes = points = 0
    maximum = 0.0
    for i, (view, frame) in enumerate(
        zip(model["frames"], data["frames"], strict=True)
    ):
        assert view["name"] == frame["name"]
        s = frame["state"]
        assert len(view["cells"]) == len(cells)
        assert sum(s["active_elements"]) == view["active"]
        used = set()
        for j, (flag, entry) in enumerate(
            zip(s["active_elements"], view["cells"], strict=True)
        ):
            if not flag:
                assert entry is None
                inactive += 1
                continue
            used.update(cells[j])
            active += 1
            weight = zz = e = p = 0.0
            for index in groups[j]:
                material = s["material_states"][index]
                stress = material["effective_stress_compression_positive_kpa"]
                w = layout[index]["weight_m3"]
                weight += w
                zz += w * stress[2]
                p += w * sum(stress[:3]) / 3
                e += w * material["void_ratio"]
                points += 1
            expected = np.asarray([p, zz, e]) / weight
            diff = np.max(np.abs(np.asarray(entry[2:]) - expected))
            assert diff < 1e-10
            maximum = max(maximum, float(diff))
        u = np.asarray(s["displacement_m"])
        ref = np.asarray(
            s.get("display_reference_displacement_m")
            or data.get("reference_displacement_m", np.zeros_like(u))
        )
        prev = np.asarray(data["frames"][max(i - 1, 0)]["state"]["displacement_m"])
        if i and data["case"]["stages"][i - 1]["kind"] == "birth":
            prev = np.asarray(
                next(
                    a for a in data["transition_audits"] if a["stage"] == frame["name"]
                )["prepared_state"]["displacement_m"]
            )
        for key, field in [("total", u), ("u", u - ref), ("increment", u - prev)]:
            assert len(view[key]) == len(u) == len(model["xyz"])
            for j, a in enumerate(view[key]):
                if j in used:
                    assert np.array_equal(a, 1000 * field[j])
                else:
                    assert a is None
        nodes += len(used)
    print(
        dict(
            active_elements=active,
            inactive_elements=inactive,
            active_nodes=nodes,
            integration_points=points,
            max_average_difference=maximum,
        )
    )


if __name__ == "__main__":
    if not __debug__:
        raise ValueError("enable assertions")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("result", type=Path)
    parser.add_argument("page", type=Path)
    args = parser.parse_args()
    verify(args.result, args.page)
