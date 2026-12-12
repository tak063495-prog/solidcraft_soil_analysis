"""Compare all summary columns with the raw node and JOINT records."""

import csv
import json
import math
import sys
from pathlib import Path


def same(row, key, value):
    if not math.isclose(float(row[key]), value, abs_tol=1e-14, rel_tol=1e-13):
        raise ValueError((key, row[key], value))


def compare(job, expected):
    def load(name):
        return json.loads((job / name).read_bytes())

    run = load("stage-results.json")
    checks = load("stage-verification.json")["frames"]
    mesh = load("ground/mesh.json")
    cells = mesh.get("tetrahedra10") or mesh["tetrahedra"]
    with (job / "stage-summary.csv").open(encoding="utf8", newline="") as stream:
        records = list(csv.DictReader(stream))
    if expected is not None and len(records) != expected:
        raise ValueError(job.name)
    for i, (record, frame, check) in enumerate(
        zip(records, run["frames"], checks, strict=True)
    ):
        state = frame["state"]
        same(record, "frame_index", i)
        same(
            record,
            "independent_relative_force_residual",
            check.get(
                "independent_force_residual", check.get("relative_force_residual")
            ),
        )
        active = [
            c for c, use in zip(cells, state["active_elements"], strict=True) if use
        ]
        nodes = sorted({j for c in active for j in c})
        same(record, "active_nodes", len(nodes))
        same(record, "active_elements", len(active))
        vectors = state["displacement_m"]

        def norm(j, vectors=vectors):
            return math.sqrt(math.fsum(x * x for x in vectors[j])) * 1000

        def z(j, vectors=vectors):
            return vectors[j][2] * 1000

        for key, agg, function in [
            ("max_total_norm", max, norm),
            ("min_total_z", min, z),
        ]:
            node = int(record[key + "_node"])
            if node not in nodes:
                raise ValueError("inactive node")
            same(record, key + "_mm", agg(map(function, nodes)))
            same(record, key + "_mm", function(node))
        if "joint_results" in frame:
            w = []
            opened = []
            slip = []
            pressure = []
            for point, obs, contact in zip(
                run["joint_integration_points"],
                frame["joint_results"]["points"],
                state["joints"]["points"],
                strict=True,
            ):
                if obs["active"]:
                    area = point["weight_m2"]
                    w.append(area)
                    opened.append(area * (contact["status"] == "open"))
                    slip.append(area * (contact["status"] == "slip"))
                    pressure.append(
                        -area * math.sumprod(contact["normal"], contact["traction_kpa"])
                    )
            total = math.fsum(w)
            same(record, "active_joint_m2", total)
            same(record, "opening_percent", 100 * math.fsum(opened) / total)
            same(record, "sliding_percent", 100 * math.fsum(slip) / total)
            same(record, "effective_contact_kpa", math.fsum(pressure) / total)
        elif "active_joint_m2" in record:
            raise ValueError("spurious contact columns")
    print(job.name, len(records), len(records) * len(records[0]), "values matched")
    return len(records)


if __name__ == "__main__":
    examples = Path(sys.argv[1])
    for case, count in {"Column": 3, "WetCycle": 7, "SeepageReset": 9}.items():
        compare(examples / case, count)
    compare(Path(sys.argv[2]), None)
