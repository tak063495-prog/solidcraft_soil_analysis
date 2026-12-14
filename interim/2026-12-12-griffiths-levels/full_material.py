"""Compare the independent and reflected material histories at the same gravity."""

import argparse
import json
from pathlib import Path

import numpy as np
from audit_level import sha
from audit_managed import require
from capture_depth import FULL_MESH
from fine_half import FINE_MESH, geometry, validate
from fine_history import audit_path
from full_check import load_field, snapshot, verify_record
from half_force import Assembly, delta, mapping, reflect
from half_path import frame
from reflected_points import paired_errors
from retain import check_stages
from secant_path import read
from slope_section import volume_rule


def fields_at(job, model, audit, name):
    """Recover only accepted states. Verify the stored point order and balance."""
    mesh = FULL_MESH if name == "full" else FINE_MESH
    meta = validate(job, mesh)
    require(audit["job_id"] == meta["job_id"], "different job")
    source = audit[name]["source"]["generation"]
    rec, run = snapshot(job, meta, None if source in ("final", "stopped") else source)
    state, fields = frame(model, run, rec, [], meta["binding"]["identity"])
    require(state == audit[name], "different material state")
    return fields


def locations(model):
    nodes = model.corners
    return nodes[:, :1] + volume_rule()[:, :3] @ (nodes[:, 1:] - nodes[:, :1])


def peak(actual, other, xyz):
    require(
        actual.shape == other.shape and actual.shape[:2] == xyz.shape[:2],
        "different point fields",
    )
    gap = np.abs(actual - other)
    key = tuple(int(i) for i in np.unravel_index(gap.argmax(), gap.shape))
    e, q = key[:2]
    return {
        "element_index": e,
        "local_index": q,
        "component_index": key[2] if len(key) == 3 else None,
        "xyz_m": xyz[e, q].tolist(),
        "full": float(actual[key]),
        "reflected": float(other[key]),
        "absolute_difference": float(gap[key]),
    }


def compare(actual, other, xyz, weights):
    metrics = delta(actual, other)
    require(
        actual["eq"].shape == weights.shape == xyz.shape[:2]
        and xyz.shape[2:] == (3,)
        and weights.shape[1] == 27
        and len(weights) % 6 == 0
        and np.all(weights > 0)
        and np.isfinite(weights).all(),
        "different quadrature",
    )
    active = actual["eq"] > 0
    projected = other["eq"] > 0
    diff = actual["work"] - other["work"]
    # Sum magnitudes before grouping to avoid cancelling opposite signed changes.
    mass = np.abs(diff) * weights
    by_prism = mass.reshape(2, -1, 3 * 27).sum(axis=(0, 2))
    total = float(by_prism.sum())
    ranked = np.argsort(-by_prism, kind="stable")[:10]
    return {
        **metrics,
        "positive_only_full": int((active & ~projected).sum()),
        "positive_only_reflected": int((projected & ~active).sum()),
        "volume_fraction_changed": float(
            weights[active != projected].sum() / weights.sum()
        ),
        "work_signed_difference_kn_m": float((weights * diff).sum()),
        "work_absolute_difference_kn_m": total,
        "top_prisms_by_absolute_work_difference": [
            {"id": int(i) + 1, "kn_m": float(by_prism[i])}
            for i in ranked
            if by_prism[i] > 0
        ],
        "top_share": float(by_prism[ranked].sum() / total) if total else None,
        "peaks": {k: peak(actual[k], other[k], xyz) for k in ("s", "p", "eq", "work")},
    }


def match(audit, half, half_path):
    pair = audit["at_same_load"]
    require(
        pair is not None
        and pair["half_job"] == half["job_id"]
        and pair["half_audit_sha256"] == sha(half_path)
        and pair["half_source"] == half["front"]["source"]["generation"]
        and half["independent_full_width_solve"] is False
        and half["reflected_mesh_sha256"] == FULL_MESH
        and half["front_mesh_sha256"] == FINE_MESH
        and half["front"]["progress"] == audit["full"]["progress"]
        and pair["same_steps"]
        == all(half["front"][k] == audit["full"][k] for k in ("accepted", "rejected")),
        "different reflection or load",
    )
    if pair["half_source"] == "final":
        check_stages(half["front_verification"], 4800)


def analyze(full_job, half_job, path):
    require(__debug__, "assertions required")
    audit = read(path)
    suffix = path.stem.removeprefix("fine-full-")
    verify_record(audit, int(suffix) if suffix.isdecimal() else suffix)
    pair = audit["at_same_load"]
    require(pair is not None, "no half-width result at this load")
    source = pair["half_source"]
    half_path = audit_path(source, source in ("final", "stopped"))
    half = read(half_path)
    match(audit, half, half_path)
    small, large = geometry()
    ground = read(full_job / "inputs/ground.json")
    front = Assembly(small, ground)
    paired = Assembly(large, ground)
    layers = mapping(front, paired)
    xyz = locations(paired)
    geometry_check = paired_errors(xyz, paired.weights)
    np.testing.assert_allclose(
        locations(front), xyz[: len(front.nodes)], rtol=0, atol=1e-11
    )
    small_fields = fields_at(half_job, front, half, "front")
    reflected = reflect(small_fields, layers)
    gravity = audit["full"]["progress"]
    require(
        paired.equilibrium(reflected, gravity) == half["reflected_assembly"],
        "different reflected equilibrium",
    )
    full = fields_at(full_job, paired, audit, "full")
    require(
        np.array_equal(full["u"], load_field(path, audit)),
        "different retained displacement",
    )
    # The front layer of the independent solve is also reflected to isolate
    # front/back asymmetry from differences between the two solution histories.
    own = {
        k: v[layers[0]] if k == "u" else v[: len(front.nodes)] for k, v in full.items()
    }
    mirror = delta(full, reflect(own, layers))
    measured = compare(full, reflected, xyz, paired.weights)
    for d, expected in (
        (mirror, audit["mirror_difference"]["mm"]),
        (measured, pair["maximum"]["mm"]),
    ):
        require(
            np.isclose(d["max_displacement_mm"], expected, rtol=1e-12, atol=1e-22),
            "different displacement maximum",
        )
    return {
        "full_audit_sha256": sha(path),
        "half_audit_sha256": sha(half_path),
        "gravity": gravity,
        "same_steps": pair["same_steps"],
        "integration_points": int(paired.weights.size),
        "geometry": geometry_check,
        "mirror_in_full": mirror,
        "against_reflection": measured,
        "benchmark_verdict": None,
    }


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("full", type=Path)
    cli.add_argument("half", type=Path)
    cli.add_argument("audits", nargs="+", type=Path)
    cli.add_argument("--check", action="store_true")
    args = cli.parse_args()
    for path in args.audits:
        result = analyze(
            args.full.resolve(strict=True), args.half.resolve(strict=True), path
        )
        out = path.with_suffix(".material.json")
        if args.check:
            require(read(out) == result, "different material comparison")
        else:
            with out.open("x", encoding="utf8", newline="\n") as stream:
                print(json.dumps(result, indent=2, allow_nan=False), file=stream)
        diffs = result["against_reflection"]
        print(
            path.stem,
            diffs["max_stress_component_kpa"],
            diffs["return_mismatches"],
            diffs["work_absolute_difference_kn_m"],
            flush=True,
        )
