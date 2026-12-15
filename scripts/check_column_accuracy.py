"""Compare mean settlement on the same mesh at fixed loading and unloading endpoints."""

import argparse
import base64
import csv
import hashlib
import json
import math
import re
import subprocess
from pathlib import Path

if __package__:
    from .trial_pack import fingerprint
else:
    from trial_pack import fingerprint


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def catalogue(folder):
    html = (folder / "pressure.html").read_text(encoding="utf8")
    (raw,) = re.findall("^const catalog=(.+);$", html, re.MULTILINE)
    return json.loads(raw)["cases"]["MccColumn"]


def response(folder, solver, mesh, ground, deck, coords, run):
    stages = folder / "stages.json"
    result = folder / "stage-results.json"
    if run:
        folder.mkdir()
        stages.write_bytes(json.dumps(deck).encode())
        subprocess.run(
            [solver, "solve-stages", mesh, ground, stages, result], check=True
        )
    assert json.loads(stages.read_bytes()) == deck
    raw = result.read_bytes()
    data = json.loads(raw)
    provenance = data["provenance"]
    assert provenance["solver_binary_sha256"] == digest(solver)
    # Rust hashes the deserialized inputs including defaults, not raw files.
    # Bind each comparison to the full, catalogued 1.0.1 solution below.
    case = data["case"]
    for key in ("mcc_midpoint_refinement", "material_maximum_substep"):
        assert case["settings"].pop(key, False) == deck["settings"][key]
    identity = (
        provenance["mesh_sha256"],
        provenance["ground_sha256"],
        case,
        data["ground"],
    )
    assert data["complete"] and not data["failure_reason"]
    frames = data["frames"]
    assert [f["name"] for f in frames] == [
        "initial_equilibrated",
        "small_reload",
        "small_unload",
    ]
    assert [f["state"]["surface_pressure_kpa"] for f in frames] == [
        0,
        deck["stages"][0]["target_pressure_kpa"],
        0,
    ]
    ref = data["reference_displacement_m"]
    values = []
    for f in frames:
        assert 0 <= f["relative_force_residual"] <= 1e-8
        u = f["state"]["displacement_m"]
        mean = math.fsum(u[i][2] - ref[i][2] for i in coords) / len(coords)
        assert math.isclose(
            mean,
            f["monitors"]["surface"]["mean_displacement_z_m"],
            abs_tol=1e-16,
            rel_tol=1e-12,
        )
        values.append(-1000 * mean)
    assert values[0] == 0
    return values[1:], identity, fingerprint(raw)


def audit(old, new, work, output, run):
    mesh = new / "MccColumn/mesh.json"
    ground = new / "MccColumn/ground.json"
    solver = new / "bin/soil-fem-3d.exe"
    assert mesh.read_bytes() == (old / "MccColumn/mesh.json").read_bytes()
    assert ground.read_bytes() == (old / "MccColumn/ground.json").read_bytes()
    nodes = json.loads(mesh.read_bytes())["node_sets"]["top"]
    assert len(set(nodes)) == len(nodes) == 4
    if run:
        work.mkdir()
    rows = []
    for tick, a, b in zip(range(1, 21), catalogue(old), catalogue(new), strict=True):
        pressure = tick / 4
        assert a["pressure_kpa"] == b["pressure_kpa"] == pressure
        deck = json.loads(base64.b64decode(a["deck"], validate=True))
        settings = deck["settings"]
        assert settings["relative_force_tolerance"] == 1e-8
        settings.update(mcc_integration="midpoint", mcc_midpoint_refinement=True)
        assert json.loads(base64.b64decode(b["deck"], validate=True)) == deck
        responses = []
        for name, cap in (("screened", 1e-3), ("fine", 5e-6), ("finer", 2.5e-6)):
            settings.update(
                material_maximum_substep=cap, mcc_midpoint_refinement=name == "screened"
            )
            path = work / f"grid-{name}-{pressure:.2f}"
            values, identity, stamp = response(
                path, solver, mesh, ground, deck, nodes, run
            )
            if name == "screened":
                assert stamp == b["fingerprint"]
                baseline = identity
            else:
                assert identity == baseline
            responses.append(values)
        for j, metric in enumerate(("loaded_mm", "remaining_mm")):
            value, check, reference = (pair[j] for pair in responses)
            assert math.isclose(value, b[metric], rel_tol=1e-12) and reference > 0
            errors = [
                100 * abs(x - reference) / reference for x in (a[metric], value, check)
            ]
            rows.append([pressure, metric, a[metric], value, check, reference, *errors])
    with output.open("x", encoding="utf-8-sig", newline="") as stream:
        writer = csv.writer(stream)
        writer.writerow(
            [
                "pressure_kpa",
                "metric",
                "previous_mm",
                "refined_mm",
                "check_mm",
                "reference_mm",
                "previous_diff_pct",
                "refined_diff_pct",
                "fine_pair_diff_pct",
            ]
        )
        writer.writerows(rows)
    print(
        "maximum relative differences (%)",
        [max(r[i] for r in rows) for i in (-3, -2, -1)],
    )
    print("above 0.1% before/after", [sum(r[i] > 0.1 for r in rows) for i in (-3, -2)])
    assert all(r[-2] < r[-3] and r[-2] <= 0.1 and r[-1] <= 0.1 for r in rows)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("old", "new", "work", "csv"):
        parser.add_argument(name, type=Path)
    parser.add_argument("--saved", action="store_true", help="read existing runs")
    args = parser.parse_args()
    if not __debug__:
        parser.error("enable assertions")
    audit(args.old, args.new, args.work, args.csv, not args.saved)
