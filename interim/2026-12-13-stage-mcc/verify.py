"""Independent principal-stress and history audit for the CAD MCC cycle."""

import argparse
import csv
import hashlib
import json
import math
from pathlib import Path

import numpy as np


def digest(path):
    with path.open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def load(folder):
    with (folder / "stress.csv").open(encoding="utf-8", newline="") as stream:
        rows = list(csv.DictReader(stream))
    by_id = {(int(r["frame_index"]), int(r["point_id"])): r for r in rows}
    assert len(rows) == len(by_id)
    assert all(r["active"] == "1" for r in rows)
    return by_id


def audit(job, output):
    result = job / "stage-results.json"
    run = json.loads(result.read_bytes())
    models = {m["id"]: m["mcc"] for m in run["ground"]["materials"]}
    rows = load(output / "all")
    a, b = load(output / "lower"), load(output / "upper")
    assert not a.keys() & b.keys() and a | b == rows
    assert all(t["region_id"] == "1" for t in a.values()) and all(
        t["region_id"] == "2" for t in b.values()
    )
    assert len(rows) == len(run["integration_points"]) * len(run["frames"])
    errors = {}
    frames = []
    for s, frame in enumerate(run["frames"]):
        yields = []
        caps = []
        state = frame["state"]
        for j, raw in enumerate(state["material_states"]):
            row = rows[s, j]
            meta = run["integration_points"][j]
            e = meta["element_index"]
            mid = state["element_material_ids"][e]
            assert int(row["element_id"]) == e and int(row["material_id"]) == mid
            assert [float(row[k + "_m"]) for k in "xyz"] == meta["position_m"]
            x, y, z, xy, yz, zx = raw["effective_stress_compression_positive_kpa"]
            principal = np.linalg.eigvalsh([[x, xy, zx], [xy, y, yz], [zx, yz, z]])
            p = float(np.mean(principal))
            q = float(np.linalg.norm(principal - p)) * math.sqrt(1.5)
            pc = raw["preconsolidation_pressure_kpa"]
            m = models[mid]["critical_state_m"]
            f = (q * q + m * m * p * (p - pc)) / (m * m * pc * pc)
            eps = sum(raw["plastic_strain_compression_positive"][:3])
            for key, value in {
                "p_effective_kpa": p,
                "q_kpa": q,
                "preconsolidation_pressure_kpa": pc,
                "critical_state_m": m,
                "normalized_yield": f,
                "plastic_volumetric_strain_compression_positive": eps,
                "void_ratio": raw["void_ratio"],
            }.items():
                delta = abs(float(row[key]) - value)
                assert delta < 1e-11, (s, j, key, delta)
                errors[key] = max(errors.get(key, 0), delta)
            yields.append(f)
            caps.append(pc)
        assert abs(max(yields) - frame["maximum_normalized_yield"]) < 1e-12
        frames.append(
            {
                "stage": frame["name"],
                "points": len(caps),
                "near_yield": sum(abs(f) <= 1e-8 for f in yields),
                "maximum_normalized_yield": max(yields),
                "maximum_pc_kpa": max(caps),
                "first_peak_id": caps.index(max(caps)),
                "above_initial_pc": sum(
                    pc > float(rows[0, i]["preconsolidation_pressure_kpa"])
                    for i, pc in enumerate(caps)
                ),
            }
        )
    return {
        "result_sha256": digest(result),
        "manifests": {
            tag: digest(output / tag / "stress.json")
            for tag in ("all", "lower", "upper")
        },
        "sample_sha256": digest(output / "lower" / "index.html"),
        "maximum_absolute_errors": errors,
        "frames": frames,
    }


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("job", type=Path)
    cli.add_argument("output", type=Path)
    args = cli.parse_args()
    if not __debug__:
        raise SystemExit("enable assertions")
    report = audit(args.job, args.output)
    with (args.output / "audit.json").open("x", encoding="utf8", newline="\n") as fp:
        print(json.dumps(report, allow_nan=False, indent=2), file=fp)
    print(report["maximum_absolute_errors"])
