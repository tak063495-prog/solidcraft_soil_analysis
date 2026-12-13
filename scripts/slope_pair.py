"""Compare two saved slope equilibria at exactly the same release fraction."""

import argparse
import copy
import json
import re
from pathlib import Path

import numpy as np
import slope_section as sec
from slope_section import array, require


def compatible_case(case):
    # Keep paths, forces, materials, substep sizes and tolerances identical.
    data = copy.deepcopy(case)
    settings = data["settings"]
    for key in (
        "geostatic_aitken",
        "geostatic_secant",
        "geostatic_retain_iterate",
        "geostatic_recheck_step",
        "tangent_perturbation",
    ):
        settings.pop(key, None)
    solver = settings.get("linear_solver", {})
    if solver.get("method") == "sparse_gmres_ilu0":
        options = solver.get("options", {})
        restart = options.pop("restart", None)
        if "coordinate_polish" in options:
            polish = options.pop("coordinate_polish")
            require(
                type(polish) is bool
                and (not polish or "compensate_after_restarts" in options),
                "invalid coordinate polish condition",
            )
        if "compensate_after_restarts" in options:
            at = options.pop("compensate_after_restarts")
            require(
                type(restart) is int
                and 1 <= restart <= 500
                and type(at) is int
                and at > 0
                and type(options.get("maximum_iterations")) is int
                and at * restart < options["maximum_iterations"],
                "invalid restart compensation",
            )
        if "ilut" in options:
            factor = options.pop("ilut")
            require(
                isinstance(factor, dict)
                and set(factor) == {"drop_tolerance", "fill_limit"}
                and type(factor["drop_tolerance"]) in (int, float)
                and 0 <= factor["drop_tolerance"] <= 1
                and type(factor["fill_limit"]) is int
                and 1 <= factor["fill_limit"] <= 4096,
                "invalid ILUT factor",
            )
            if "ilut_after_restarts" in options:
                after = options.pop("ilut_after_restarts")
                require(
                    type(restart) is int
                    and 1 <= restart <= 500
                    and type(after) is int
                    and after > 0
                    and type(options.get("maximum_iterations")) is int
                    and after * restart < options["maximum_iterations"],
                    "invalid ILUT switch",
                )
        require("ilut_after_restarts" not in options, "missing ILUT factor")
    return data


def read(mesh, folder, *, stopped=False):
    job = sec.verified_job((folder / "job.json").read_bytes(), mesh.mesh_digest)
    if stopped:
        rec, run = sec.read_failed(folder, job)
        count = rec["accepted"]
        source = {
            "result_sha256": rec["result_sha256"],
            "progress_sha256": rec["progress_sha256"],
            "failure_reason": run["failure_reason"],
        }
    else:
        rec, run = sec.read_snapshot(folder, job)
        count = rec["generation"] * job["binding"]["checkpoint_interval"]
        source = {"checkpoint_sha256": rec["checkpoint_sha256"]}
    ground = job["binding"]["files_sha256"]["inputs/ground.json"]
    require(re.fullmatch("[0-9a-f]{64}", ground), "missing ground hash")
    attempts = sec.checked_history(run, count, [], stopped=stopped)
    last = next(a for a in reversed(attempts) if a["accepted"])
    if stopped:
        source["failed_target"] = attempts[-1]["progress_to"]
    geo = run["geostatic"]
    state, seed = geo["last_committed"], geo["seed"]
    n = len(mesh.volumes)
    points = run["integration_points"]
    weights = sec.quadrature(points, mesh.volumes, mesh.corners).ravel()
    xyz = array([p["position_m"] for p in points], (27 * n, 3))
    materials, strain = sec.point_fields(state, n)
    _, initial = sec.point_fields(seed, n)
    require(np.all(strain >= initial), "decreasing plastic strain")
    stress = array(
        [p["effective_stress_compression_positive_kpa"] for p in materials], (27 * n, 6)
    )
    branch = np.array([sec.LABELS.index(p["last_return"]) for p in materials])
    u = array(state["displacement_m"], mesh.xyz.shape) - array(
        seed["displacement_m"], mesh.xyz.shape
    )
    return {
        "ground": ground,
        "case": compatible_case(run["case"]),
        "seed": sec.sha(sec.compact(seed).encode()),
        "applied": array(state["applied_nodal_load_kn"], (mesh.xyz.size,)),
        "progress": geo["progress"],
        "meta": {
            "job": job["job_id"],
            **source,
            "solver_sha256": run["provenance"]["solver_binary_sha256"],
            "settings": run["case"]["settings"],
            "generation": rec["generation"],
            "accepted": count,
            "rejected": len(attempts) - count,
            "final_relative_force": last["relative_force_residual"],
            "accepted_newton": sum(
                a["newton_iterations"] for a in attempts if a["accepted"]
            ),
        },
        "weights": weights,
        "points": xyz,
        "displacement_mm": u * 1000,
        "plastic_microstrain": strain.reshape(-1, 1) * 1e6,
        "effective_stress_kpa": stress,
        "return": branch,
    }


def squared(v, tensor=False):
    # Symmetric stresses contain three normal and three shear components.
    factors = np.array([1, 1, 1, 2, 2, 2]) if tensor else 1
    return np.sum(factors * v**2, axis=1)


def measure(a, b, weights, xyz, *, tensor=False):
    def rms(s):
        return float(np.sqrt(np.average(s, weights=weights)))

    error = squared(b - a, tensor)
    baseline = rms(squared(a, tensor))
    delta = rms(error)
    i = int(np.argmax(error))
    return {
        "baseline_rms": baseline,
        "candidate_rms": rms(squared(b, tensor)),
        "difference_rms": delta,
        "relative_to_baseline": delta / baseline if baseline else None,
        "largest_difference": {
            "index": i,
            "xyz_m": xyz[i].tolist(),
            "norm": float(np.sqrt(error[i])),
            "baseline": a[i].tolist(),
            "candidate": b[i].tolist(),
        },
    }


def compare(mesh, a, b):
    require(a["progress"] == b["progress"], "different release fractions")
    require(
        a["ground"] == b["ground"] and a["seed"] == b["seed"],
        "different ground or seed",
    )
    require(a["case"] == b["case"], "different case or tolerances")
    for key in ("weights", "points", "applied"):
        require(np.array_equal(a[key], b[key]), "different " + key)
    w = a["weights"]
    mismatch = a["return"] != b["return"]
    changes = {}
    for (left, right), count in zip(
        *np.unique(
            np.column_stack((a["return"][mismatch], b["return"][mismatch])),
            axis=0,
            return_counts=True,
        ),
        strict=True,
    ):
        changes[sec.LABELS[left] + " -> " + sec.LABELS[right]] = int(count)
    result = {
        "schema": "soil-fem-slope-pair/1",
        "mesh_sha256": mesh.mesh_digest,
        "ground_sha256": a["ground"],
        "seed_sha256": a["seed"],
        "progress": a["progress"],
        "baseline": a["meta"],
        "candidate": b["meta"],
        "nodes": len(mesh.xyz),
        "integration_points": len(w),
        "last_return_differences": {
            "count": int(mismatch.sum()),
            "volume_fraction": float(w[mismatch].sum() / w.sum()),
            "counts": changes,
        },
    }
    for field in ("displacement_mm", "plastic_microstrain", "effective_stress_kpa"):
        nodal = field == "displacement_mm"
        row = measure(
            a[field],
            b[field],
            None if nodal else w,
            mesh.xyz if nodal else a["points"],
            tensor=field == "effective_stress_kpa",
        )
        if not nodal:
            peak = row["largest_difference"]
            peak["element"], peak["local"] = divmod(peak["index"], 27)
        result[field] = row
    return result


def cell_differences(cells, a, b):
    """Peak of pointwise differences, never the difference of two peaks."""
    fields = []
    for field in ("displacement_mm", "plastic_microstrain", "effective_stress_kpa"):
        delta = squared(b[field] - a[field], field == "effective_stress_kpa")
        if field == "displacement_mm":
            ids = cells
        else:
            ids = np.arange(len(delta)).reshape(len(cells), 27)
        # A shared maximum at multiple nodes uses the smallest global ID.
        ids = np.sort(ids, axis=1)
        peak = ids[np.arange(len(cells)), np.argmax(delta[ids], axis=1)]
        fields.append([np.sqrt(delta[peak]).tolist(), peak.tolist()])
    changes = np.count_nonzero(
        (a["return"] != b["return"]).reshape(len(cells), 27), axis=1
    )
    return {"peaks": fields, "changed": changes.tolist()}


def render(data):
    template = Path(__file__).with_suffix(".html").read_text(encoding="utf8")
    require(template.count("__PAIR__") == 1, "invalid slope-pair template")
    # Preserve the exact template used by archived checkpoint comparisons.
    if not any(
        "compensate_after_restarts"
        in side.get("settings", {}).get("linear_solver", {}).get("options", {})
        for item in [data, *data.get("later", [])]
        for side in (
            item.get("summary", {}).get("baseline", {}),
            item.get("summary", {}).get("candidate", {}),
        )
    ):
        start = template.index(" if(options?.compensate_after_restarts)")
        end = template.index(" row('conditions'", start)
        template = template[:start] + template[end:]
    if data.get("summary", {}).get("baseline", {}).get("generation") == "stopped":
        require(
            data["summary"]["candidate"]["generation"] == "stopped"
            and not data.get("later"),
            "expected a single pair of failed jobs",
        )
        template = (
            template.replace("初期釣合いの途中", "停止前の最終受理状態")
            .replace("保存世代", "比較対象")
            .replace("meta.generation,", "'停止前',")
        )
    return template.replace(
        "__PAIR__", sec.compact(data).replace("<", "\\u003c")
    ).encode()


def assess(mesh_path, baseline, candidate, *, view=False, failed_pair=False):
    mesh = sec.Sections(mesh_path)
    a = read(mesh, baseline, stopped=failed_pair)
    b = read(mesh, candidate, stopped=failed_pair)
    report = compare(mesh, a, b)
    if not view:
        return report
    raw = mesh_path.read_bytes()
    require(sec.sha(raw) == mesh.mesh_digest, "changed mesh")
    _, cells = sec.geometry(json.loads(raw))
    return {"summary": report, "view": mesh.view, **cell_differences(cells, a, b)}


def attach_comparison(data, frame):
    """Keep the two jobs fixed as the common load increases."""
    prior = data["later"][-1] if data.get("later") else data
    before, after = prior["summary"], frame["summary"]
    require(
        data["view"] == frame["view"]
        and all(
            before[k] == after[k]
            for k in ("mesh_sha256", "ground_sha256", "seed_sha256")
        )
        and len(frame["changed"]) == len(data["changed"]),
        "different mesh, ground or initial state",
    )
    require(after["progress"] > before["progress"], "loads must increase")
    for side in ("baseline", "candidate"):
        left, right = before[side], after[side]
        require(
            all(left[k] == right[k] for k in ("job", "solver_sha256", "settings"))
            and right["generation"] > left["generation"]
            and right["accepted"] > left["accepted"]
            and right["rejected"] >= left["rejected"]
            and right["accepted_newton"] >= left["accepted_newton"],
            "changed job or inconsistent history",
        )
    data.setdefault("later", []).append(
        {k: frame[k] for k in ("summary", "peaks", "changed")}
    )


def export(
    mesh_path, baseline, candidate, output, check=False, *, also=(), failed_pair=False
):
    require(not (also and failed_pair), "failed jobs must be the only pair")
    for folder in (baseline, candidate, *(p for pair in also for p in pair)):
        require(
            not output.resolve().is_relative_to(folder.resolve()),
            "keep output outside source jobs",
        )
    require(
        not output.is_symlink() and (check or not output.exists()),
        "new output required",
    )
    require(output.suffix.lower() in (".html", ".json"), "expected HTML or JSON output")
    view = output.suffix.lower() == ".html"
    require(not also or view, "multiple loads require HTML")
    data = assess(mesh_path, baseline, candidate, view=view, failed_pair=failed_pair)
    for left, right in also:
        attach_comparison(data, assess(mesh_path, left, right, view=True))
    raw = (
        render(data)
        if view
        else (
            json.dumps(data, ensure_ascii=False, allow_nan=False, indent=2) + "\n"
        ).encode()
    )
    if check:
        require(output.read_bytes() == raw, "different comparison")
    else:
        with output.open("xb") as f:
            f.write(raw)
    return data["summary"] if view else data


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    for name in ("mesh", "baseline", "candidate", "output"):
        cli.add_argument(name, type=Path)
    cli.add_argument("--check", action="store_true")
    cli.add_argument(
        "--failed-pair",
        action="store_true",
        help="compare the last accepted states of two failed geostatic jobs at the same load",
    )
    cli.add_argument(
        "--also",
        nargs=2,
        action="append",
        type=Path,
        default=[],
        metavar=("BASELINE", "CANDIDATE"),
        help="compare a later pair from the same jobs in the HTML viewer (repeatable)",
    )
    args = cli.parse_args()
    result = export(
        args.mesh,
        args.baseline,
        args.candidate,
        args.output,
        args.check,
        also=args.also,
        failed_pair=args.failed_pair,
    )
    print(result["progress"], result["nodes"], result["integration_points"])
