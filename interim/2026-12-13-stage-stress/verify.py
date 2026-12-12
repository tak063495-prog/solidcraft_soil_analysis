"""Check stress CSV against original frames using deviators and shifted SVD."""

import argparse
import csv
import hashlib
import json
from pathlib import Path

import numpy as np


def require(value, message):
    if not value:
        raise ValueError(message)


def check(job, result):
    raw = (job / "stage-results.json").read_bytes()
    model = json.loads(raw)
    proof = json.loads((result / "stress.json").read_bytes())
    require(
        proof["result_sha256"] == hashlib.sha256(raw).hexdigest(), "original result"
    )
    mesh = json.loads((job / "ground/mesh.json").read_bytes())
    layout = model["integration_points"]
    selection = [
        (j, p)
        for j, p in enumerate(layout)
        if proof["region"] in (None, mesh["region_ids"][p["element_index"]])
    ]
    with (result / "stress.csv").open(encoding="utf8", newline="") as stream:
        rows = list(csv.DictReader(stream))
    require(len(rows) == len(selection) * len(model["frames"]), "row count")
    source = model["ground"]["initialization"]
    errors = {"p": 0.0, "q": 0.0, "principal": 0.0, "pressure": 0.0, "total": 0.0}
    total = 0
    analytic = 0
    for i, f in enumerate(model["frames"]):
        state = f["state"]
        tensors = []
        press = []
        saved = []
        for offset, (j, p) in enumerate(selection):
            row = rows[i * len(selection) + offset]
            owner = p["element_index"]
            region = mesh["region_ids"][owner]
            require(
                [
                    int(row[k])
                    for k in (
                        "frame_index",
                        "point_id",
                        "element_id",
                        "local_index",
                        "region_id",
                    )
                ]
                == [i, j, owner, p["local_index"], region],
                "point",
            )
            require(
                [float(row[k]) for k in ("x_m", "y_m", "z_m", "weight_m3")]
                == [*p["position_m"], p["weight_m3"]],
                "coordinates",
            )
            if not state["active_elements"][owner]:
                require(
                    row["active"] == "0"
                    and all(x == "" for x in list(row.values())[10:]),
                    "inactive",
                )
                continue
            mid = (state.get("element_material_ids") or mesh["material_ids"])[owner]
            require(row["active"] == "1" and int(row["material_id"]) == mid, "active")
            a = state["material_states"][j]
            require(float(row["void_ratio"]) == a["void_ratio"], "void ratio")
            stress = a["effective_stress_compression_positive_kpa"]
            require(
                [
                    float(row[k])
                    for k in (
                        "sigma_xx_effective_kpa",
                        "sigma_yy_effective_kpa",
                        "sigma_zz_effective_kpa",
                        "tau_xy_kpa",
                        "tau_yz_kpa",
                        "tau_zx_kpa",
                    )
                ]
                == stress,
                "stored tensor",
            )
            x, y, z = p["position_m"]
            level = source["water_level_m"]
            if job.name == "SeepageReset":
                if 1 <= i <= 7:
                    # Prescribed heads vary in x, y. Their vertical slope is
                    # one, so the analytic pressure head is independent of z.
                    water = 10 * (2 + 0.16 * x - 0.1 * y)
                    analytic += 1
                else:
                    water = 10 * max(0, (0.75 if i == 0 else 1) - z)
            else:
                water = (
                    0
                    if level is None
                    else source["water_unit_weight_kn_m3"] * max(0, level - z)
                )
            press.append(water)
            xx, yy, zz, xy, yz, zx = stress
            tensors.append([[xx, xy, zx], [xy, yy, yz], [zx, yz, zz]])
            saved.append(row)
        if not saved:
            continue
        arrays = np.array(tensors)
        mean = np.trace(arrays, axis1=1, axis2=2) / 3
        dev = arrays - mean[:, None, None] * np.eye(3)
        q = np.sqrt(1.5) * np.linalg.norm(dev, axis=(1, 2))
        # A symmetric positive definite tensor has singular values equal to
        # its eigenvalues. Shift the full tensor first, including tensile cases.
        shift = np.linalg.norm(arrays, axis=(1, 2)) + 1
        values = (
            np.linalg.svd(arrays + shift[:, None, None] * np.eye(3), compute_uv=False)
            - shift[:, None]
        )

        def field(name, records=saved):
            return np.array([float(r[name]) for r in records])

        def check_error(key, actual, reference, limit=2e-10):
            error = float(np.max(np.abs(reference - actual)))
            require(error <= limit, (key, error))
            errors[key] = max(error, errors[key])

        check_error("p", field("p_effective_kpa"), mean)
        check_error("q", field("q_kpa"), q)
        check_error("pressure", field("pore_pressure_kpa"), np.array(press))
        check_error("total", field("p_total_kpa"), mean + press)
        check_error("total", field("sigma_zz_total_kpa"), arrays[:, 2, 2] + press)
        for k in range(3):
            check_error(
                "principal", field(f"sigma_{k + 1}_effective_kpa"), values[:, k]
            )
        total += len(saved)
    return {
        "manifest": proof,
        "frames": len(model["frames"]),
        "points": len(selection),
        "active": total,
        "inactive": len(rows) - total,
        "affine_darcy_samples": analytic,
        "maximum_absolute_error_kpa": errors,
    }


def verify(cad, examples, output):
    cases = {}
    for name, original in [
        ("Column", examples / "Column"),
        ("WetCycle", examples / "WetCycle"),
        ("SeepageReset", examples / "SeepageReset"),
        ("excavation", cad / "excavation"),
        ("dry", cad / "dry"),
        ("wet", cad / "wet"),
        ("layer", cad / "excavation"),
    ]:
        cases[name] = check(original, output / name)
        print(
            name,
            cases[name]["active"],
            cases[name]["maximum_absolute_error_kpa"],
            flush=True,
        )
    with (output / "checked.json").open("x", encoding="utf8", newline="\n") as stream:
        print(json.dumps(cases, indent=2, allow_nan=False), file=stream)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    for arg in ("cad", "examples", "output"):
        p.add_argument(arg, type=Path)
    a = p.parse_args()
    verify(a.cad, a.examples, a.output)
