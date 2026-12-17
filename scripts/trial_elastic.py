"""Independent confined-elasticity acceptance checks for the Windows package."""

import argparse
import csv
import json
import math
import subprocess
from pathlib import Path

# E in kPa, nu, each layer 0.5 m thick, base first.
CASES = {
    "two_layers": ((10000, 0.10), (20000, 0.24)),
    "swapped": ((20000, 0.24), (10000, 0.10)),
    "confined": ((15000, 0.42), (15000, 0.42)),
}
PRESSURES = (0.0, 0.25, 1.37, 5.0, 2.13, 0.0)
LIMITS = {
    "displacement_m": 1e-11,
    "stress_kpa": 1e-7,
    "balance_kn": 1e-7,
    "report_mm": 1e-8,
    "relative_residual": 1e-8,
}


def settlement(layers, height, q):
    # Zero lateral strain, linear elasticity; equilibrium at q=0 cancels
    # the non-uniform initial body-load field of the tetrahedral mesh.
    return q * sum(
        min(max(height - i / 2, 0), 0.5) * (1 + nu) * (1 - 2 * nu) / (young * (1 - nu))
        for i, (young, nu) in enumerate(layers)
    )


def require(ok, msg):
    if not ok:
        raise ValueError(msg)


def make_deck(root, dest, layers):
    dest.mkdir()
    mesh, ground, stages = [
        json.loads((root / "Column" / (name + ".json")).read_bytes())
        for name in ("mesh", "ground", "stages")
    ]
    require(
        mesh["nodes"]
        == [[x, y, z] for z in (0, 0.5, 1) for y in (0, 1) for x in (0, 1)]
        and mesh["material_ids"] == [1] * 6 + [2] * 6,
        "changed column geometry",
    )
    ground["initialization"]["geostatic"]["verification_reject_once"] = False
    for i, (mat, (young, poisson), weight) in enumerate(
        zip(ground["materials"], layers, (20, 18), strict=True), 1
    ):
        require(mat["id"] == i, "changed layer")
        mat["unit_weight_kn_m3"] = weight
        mat["mohr_coulomb"].update(young_kpa=young, poisson=poisson, cohesion_kpa=100.0)
    stages["stages"] = [
        {"kind": "pressure", "name": f"pressure_{i}", "target_pressure_kpa": q}
        for i, q in enumerate(PRESSURES[1:], 1)
    ]
    stages["verification_reject_once_stages"] = []
    for key, value in (("ground", ground), ("stages", stages), ("mesh", mesh)):
        (dest / (key + ".json")).write_bytes(
            json.dumps(value, allow_nan=False, indent=2).encode()
        )


def check_result(result, csv_rows, layers):
    frames = result["frames"]
    require(
        result["schema"] == "soil-fem-stage-result/4"
        and result["complete"] is True
        and len(frames) == len(PRESSURES) == len(csv_rows),
        "incomplete column test",
    )
    base = frames[0]["state"]
    metrics = dict.fromkeys(LIMITS, 0.0)

    def check(key, err):
        require(
            math.isfinite(err) and 0 <= err <= LIMITS[key],
            f"{key} at frame {i} outside tolerance ({err})",
        )
        metrics[key] = max(metrics[key], err)

    for i, (f, q, row) in enumerate(zip(frames, PRESSURES, csv_rows, strict=True)):
        state = f["state"]
        require(
            state["surface_pressure_kpa"] == q == float(row["pressure_kpa"])
            and row["stage"] == f["name"]
            and int(row["index"]) == i
            and len(state["displacement_m"]) == len(state["material_states"]) == 12,
            "wrong stage",
        )
        check("relative_residual", f["relative_force_residual"])
        # The two layers contribute 10 and 9 kN for the 1 m² surface.
        check("balance_kn", math.dist(f["support_reaction_kn"], [0, 0, 19 + q]))
        check("balance_kn", math.dist(f["applied_force_kn"], [0, 0, -19 - q]))
        check("balance_kn", math.dist(f["force_balance_error_kn"], [0, 0, 0]))
        check(
            "report_mm",
            abs(
                float(row["max_change_from_first_mm"]) - 1000 * settlement(layers, 1, q)
            ),
        )
        for j, (u, u0) in enumerate(
            zip(state["displacement_m"], base["displacement_m"], strict=True)
        ):
            check(
                "displacement_m",
                math.dist(u, [0, 0, u0[2] - settlement(layers, (j // 4) * 0.5, q)]),
            )
        for j, (mat, initial) in enumerate(
            zip(state["material_states"], base["material_states"], strict=True)
        ):
            require(
                mat["last_return"] == "elastic"
                and mat["equivalent_plastic_strain"] == 0
                and mat["plastic_work_kpa"] == 0,
                "unexpected yielding",
            )
            nu = layers[j // 6][1]
            lateral = q * nu / (1 - nu)
            key = "effective_stress_compression_positive_kpa"
            delta = [v - v0 for v, v0 in zip(mat[key], initial[key], strict=True)]
            check("stress_kpa", math.dist(delta, [lateral, lateral, q, 0, 0, 0]))
    return metrics


def verify(root, work):
    work.mkdir()
    records = {}
    for name, layers in CASES.items():
        inputs = work / (name + "-inputs")
        output = work / name
        make_deck(root, inputs, layers)
        subprocess.run(
            [root / "SolidCraft.exe", "--solve", inputs, output],
            check=True,
            timeout=120,
        )
        with (output / "stages.csv").open(encoding="utf-8-sig", newline="") as f:
            rows = list(csv.DictReader(f))
        result = json.loads((output / "stage-results.json").read_bytes())
        records[name] = check_result(result, rows, layers)
    report = {
        "pressures_kpa": PRESSURES,
        "cases": CASES,
        "limits": LIMITS,
        "maximum_errors": records,
    }
    (work / "elastic.json").write_text(
        json.dumps(report, allow_nan=False, indent=2) + "\n",
        encoding="utf8",
        newline="\n",
    )
    print(
        "Confined elasticity: 3 load histories, 18 frames, 216 nodal and 216 stress checks OK"
    )
    return report


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("package", type=Path)
    cli.add_argument("work", type=Path)
    args = cli.parse_args()
    verify(args.package.resolve(), args.work.resolve())
