"""Closed-form confined loading, elastic unloading and plastic reloading through the launcher."""

import argparse
import csv
import itertools
import json
import math
import subprocess
from pathlib import Path

if __package__:
    from .trial_elastic import make_deck, require
else:
    from trial_elastic import make_deck, require

# E (kPa), nu, c (kPa), friction and dilation (degrees), bottom to top.
LAYERS = ((10000.0, 0.10, 0.35, 30.0, 5.0), (20000.0, 0.16, 0.25, 20.0, 0.0))
LOADS = (0.0, 0.5, 1.5, 3.0, 5.0, 2.5, 4.0, 5.0, 6.0)
CASES = {
    "cycle": (LAYERS, LOADS),
    "reverse": (LAYERS[::-1], LOADS),
    "halves": (
        LAYERS,
        (0.0,)
        + tuple(x for a, b in itertools.pairwise(LOADS) for x in ((a + b) / 2, b)),
    ),
}
LIMITS = {
    "displacement_m": 1e-11,
    "stress_kpa": 1e-7,
    "plastic_strain": 1e-11,
    "plastic_work_kpa": 1e-10,
    "balance_kn": 1e-7,
    "report_mm": 1e-8,
    "relative_residual": 1e-8,
}


def response(layer, q, peak):
    """Axisymmetric, compression positive. Only the axial major-stress branch."""
    young, nu, cohesion, phi, psi = layer
    sin_phi = math.sin(math.radians(phi))
    sin_psi = math.sin(math.radians(psi))
    ratio = nu / (1 - nu)
    a = (1 - sin_phi) / (1 + sin_phi)
    b = 2 * cohesion * math.cos(math.radians(phi)) / (1 + sin_phi)
    require(a > ratio and peak >= q >= 0, "outside compression path")
    # At yield, sigma_h = a * sigma_v - b. Unloading follows the elastic slope.
    locked = max(0.0, (a - ratio) * peak - b)
    h = ratio * q + locked
    require(q >= h >= 0, "reverse loading requires another branch")
    # Lateral elastic and permanent strains cancel. Two equal minor stresses
    # activate both adjacent flow planes, giving equal lateral plastic strains.
    x = (1 - nu) * locked / young
    z = 2 * x * (1 - sin_psi) / (1 + sin_psi)
    axial = (q - 2 * nu * h) / young + z
    return h, -x, z, axial


def history(layer, loads):
    peak = px = pz = work = 0.0
    for q in loads:
        peak = max(peak, q)
        h, x, z, axial = response(layer, q, peak)
        flag = "compression_edge" if z > pz else "elastic"
        # The test decks take one accepted step per pressure. This checks
        # the discrete end-stress work convention, not a continuum integral.
        work += q * (z - pz) + 2 * h * (x - px)
        yield (
            axial,
            [h, h, q, 0.0, 0.0, 0.0],
            [x, x, z, 0.0, 0.0, 0.0],
            2 * (z - x) / 3,
            work,
            flag,
        )
        px, pz = x, z


def deck(root, dest, layers, loads):
    make_deck(root, dest, [(v[0], v[1]) for v in layers])
    ground, stages = (dest / (n + ".json") for n in ("ground", "stages"))
    g = json.loads(ground.read_bytes())
    # Equal water and bulk weights cancel exactly in effective stress.
    g["initialization"].update(water_level_m=1.0, water_unit_weight_kn_m3=10.0)
    for mat, (_, _, c, phi, psi) in zip(g["materials"], layers, strict=True):
        mat["unit_weight_kn_m3"] = 10.0
        mat["mohr_coulomb"].update(cohesion_kpa=c, friction_deg=phi, dilation_deg=psi)
    s = json.loads(stages.read_bytes())
    s["stages"] = [
        {"kind": "pressure", "name": f"pressure_{i}", "target_pressure_kpa": q}
        for i, q in enumerate(loads[1:], 1)
    ]
    for p, obj in ((ground, g), (stages, s)):
        p.write_bytes(json.dumps(obj, allow_nan=False, indent=2).encode())


def check_result(result, rows, layers, loads):
    frames = result["frames"]
    require(
        result["schema"] == "soil-fem-stage-result/4"
        and result["complete"] is True
        and len(frames) == len(loads) == len(rows),
        "incomplete cycle",
    )
    steps = result["attempts"]
    require(
        len(steps) == len(loads) - 1
        and all(
            a["accepted"] is True
            and a["progress_from"] == 0
            and a["progress_to"] == 1
            and a["stage"] == f"pressure_{i}"
            for i, a in enumerate(steps, 1)
        ),
        "unexpected pressure subdivision",
    )
    metrics = dict.fromkeys(LIMITS, 0.0)

    def check(key, error):
        require(
            math.isfinite(error) and 0 <= error <= LIMITS[key],
            f"frame {i} {key} outside tolerance ({error})",
        )
        metrics[key] = max(metrics[key], error)

    theory = zip(*(history(l, loads) for l in layers), strict=True)
    for i, (q, frame, row, pair) in enumerate(
        zip(loads, frames, rows, theory, strict=True)
    ):
        state = frame["state"]
        require(
            q == float(row["pressure_kpa"]) == state["surface_pressure_kpa"]
            and int(row["index"]) == i
            and frame["name"]
            == row["stage"]
            == ("initial_equilibrated" if not i else f"pressure_{i}")
            and len(state["material_states"]) == len(state["displacement_m"]) == 12,
            "wrong plastic stage",
        )
        check("relative_residual", frame["relative_force_residual"])
        for field, force in (
            ("support_reaction_kn", 10 + q),
            ("applied_force_kn", -10 - q),
            ("force_balance_error_kn", 0.0),
        ):
            check("balance_kn", math.dist(frame[field], [0.0, 0.0, force]))
        drop = [0.0, pair[0][0] / 2, (pair[0][0] + pair[1][0]) / 2]
        for j, v in enumerate(state["displacement_m"]):
            check("displacement_m", math.dist(v, [0.0, 0.0, -drop[j // 4]]))
        for field, sign in (
            ("max_total_mm", 1),
            ("max_change_from_first_mm", 1),
            ("min_z_mm", -1),
        ):
            check("report_mm", abs(float(row[field]) - sign * 1000 * drop[2]))
        for j, mat in enumerate(state["material_states"]):
            _, stress, plastic, eq, work, flag = pair[j // 6]
            require(mat["last_return"] == flag, f"unexpected plastic branch {i}/{j}")
            check(
                "stress_kpa",
                math.dist(mat["effective_stress_compression_positive_kpa"], stress),
            )
            check(
                "plastic_strain",
                math.dist(mat["plastic_strain_compression_positive"], plastic),
            )
            check("plastic_strain", abs(mat["equivalent_plastic_strain"] - eq))
            check("plastic_work_kpa", abs(mat["plastic_work_kpa"] - work))
    return metrics


def verify(root, work):
    work.mkdir()
    report = {"limits": LIMITS, "cases": {}}
    for key, (layers, loads) in CASES.items():
        inputs, output = work / (key + "-inputs"), work / key
        deck(root, inputs, layers, loads)
        subprocess.run(
            [root / "SolidCraft.exe", "--solve", inputs, output],
            check=True,
            timeout=120,
        )
        with (output / "stages.csv").open(encoding="utf-8-sig", newline="") as f:
            rows = list(csv.DictReader(f))
        result = json.loads((output / "stage-results.json").read_bytes())
        report["cases"][key] = {
            "layers": layers,
            "pressures_kpa": loads,
            "maximum_errors": check_result(result, rows, layers, loads),
        }
    (work / "plastic.json").write_text(
        json.dumps(report, allow_nan=False, indent=2) + "\n",
        encoding="utf8",
        newline="\n",
    )
    print(
        "Confined Mohr-Coulomb: 3 histories, 35 frames, 420 nodal and 420 stress/strain checks OK"
    )
    return report


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("package", type=Path)
    cli.add_argument("work", type=Path)
    args = cli.parse_args()
    verify(args.package.resolve(), args.work.resolve())
