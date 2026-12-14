"""Keep small audited samples with the verifier's JSON and no machine-local paths."""

import argparse
import gzip
import json
import shutil
from pathlib import Path

import numpy as np
from audit_level import (
    AITKEN,
    LAYERS,
    PRISMS,
    REFERENCE,
    comparison,
    diagnostic_metadata,
    sha,
)
from modes import decompose, inspect_level


def check_diagnostic_tag(level):
    expected = diagnostic_metadata(level["folder"])
    tag = level["folder"]
    mesh = level.get("files_sha256", {}).get("mesh.json")
    if (
        ("prism_order" in level) != (tag in PRISMS)
        or (tag in PRISMS and PRISMS[tag] != mesh)
        or (tag not in PRISMS and mesh in PRISMS.values())
    ):
        raise ValueError("wrong prism order or mesh")
    if ("depth_divisions" in level) != (tag in LAYERS) or (
        tag in LAYERS
        and (
            level.get("elements") != 2400
            or level.get("nodes") != 4305
            or type(level["depth_divisions"]) is not int
        )
    ):
        raise ValueError("wrong depth layer or size")
    for key in ("ilut", "ilut_after_restarts", "compensate_after_restarts"):
        if (key in level) != (key in expected) or json.dumps(
            level.get(key), sort_keys=True
        ) != json.dumps(expected.get(key), sort_keys=True):
            raise ValueError("unexpected ILUT schedule or restart compensation")
    if expected:
        if (
            any(level.get(k) != v for k, v in expected.items())
            or level.get("original_level") is not False
            or ("geostatic_aitken" in level and level["folder"] != AITKEN)
            or (level["folder"] == AITKEN and level.get("geostatic_aitken") is not True)
            or ("geostatic_secant" in level and "geostatic_secant" not in expected)
            or (
                "geostatic_secant" in expected
                and level.get("geostatic_secant") is not True
            )
            or (
                "geostatic_retain_iterate" in level
                and "geostatic_retain_iterate" not in expected
            )
            or (
                "geostatic_retain_iterate" in expected
                and level.get("geostatic_retain_iterate") is not True
            )
            or ("gmres_restart" in level and "gmres_restart" not in expected)
            or (
                "geostatic_recheck_step" in level
                and (
                    "geostatic_recheck_step" not in expected
                    or level["geostatic_recheck_step"] is not True
                )
            )
            or (
                "gmres_restart" in expected
                and type(level.get("gmres_restart")) is not int
            )
        ):
            raise ValueError("unlabelled tangent diagnostic")
    elif (
        "source_level" in level
        or "tangent_perturbation" in level
        or "geostatic_aitken" in level
        or "geostatic_secant" in level
        or "geostatic_retain_iterate" in level
        or "geostatic_recheck_step" in level
        or "gmres_restart" in level
        or level.get("original_level") is False
    ):
        raise ValueError("diagnostic relabelled as a series level")


def check_verifier(data, level):
    check_diagnostic_tag(level)
    check_stages(data, level["elements"])


def check_stages(data, elements):
    if (
        data["schema"] != "soil-fem-stage-verification/2"
        or data["raw_integration_point_roundtrip"] != "passed"
        or data["vtu_roundtrip"] != "passed"
        or len(data["frames"]) != 2
    ):
        raise ValueError("missing independent roundtrip")
    for frame, name in zip(
        data["frames"],
        ["initial_equilibrated", "retain_full_gravity_state"],
        strict=True,
    ):
        if (
            frame["stage"] != name
            or frame["active_elements"] != elements
            or frame["active_material_points"] != elements * 27
            or not 0 <= frame["independent_force_residual"] <= 1e-8
            or not frame["maximum_normalized_yield"] <= 1e-7
            or not 0 <= frame["maximum_absolute_engineering_strain_from_seed"] <= 0.05
        ):
            raise ValueError("independent verification fields disagree with the level")


def retain(source, dest):
    metrics = inspect_level(source)
    level = comparison.read(source / "level.json")
    log = (source / "audit.log").read_bytes()
    first, data = log.split(b"\n", 1)
    if not first.startswith(
        b"Exported 2 tetra10 frames and raw integration-point frames: "
    ):
        raise ValueError("unexpected export message")
    check_verifier(json.loads(data), level)
    dest.mkdir(parents=True, exist_ok=False)
    for name in ("level.json", "samples.json.gz"):
        shutil.copyfile(source / name, dest / name)
    (dest / "independent.json").write_bytes(data.replace(b"\r\n", b"\n"))
    metrics["independent_sha256"] = sha(dest / "independent.json")
    with (dest / "modes.json").open("x", newline="\n") as stream:
        print(json.dumps(metrics, indent=2, allow_nan=False), file=stream)


def verify(directory):
    info = comparison.read(directory / "modes.json")
    level = comparison.read(directory / "level.json")
    for filename, digest in [
        ("independent.json", info["independent_sha256"]),
        ("level.json", info["level_sha256"]),
        ("samples.json.gz", level["samples_sha256"]),
    ]:
        if sha(directory / filename) != digest:
            raise ValueError("retained file changed: " + filename)
    check_verifier(comparison.read(directory / "independent.json"), level)
    reference = comparison.load_reference(REFERENCE)
    if (
        level["complete_series_evaluated"] is not False
        or level["independent_audit_passed"] is not True
        or level["continuum_verdict"] != "indeterminate"
        or level["p6_complete"] is not False
        or level["reference_content_sha256"] != comparison.REFERENCE_DIGEST
        or level["reduction"] != reference["material_reduction_factor"]
        or level["folder"] != info["folder"]
    ):
        raise ValueError("incorrect claim or reference")
    with gzip.open(directory / "samples.json.gz", "rt") as f:
        samples = json.load(f)
    result = decompose(reference, samples)
    for key in (
        "relative_rms",
        "relative_common_shape",
        "relative_depth_scatter",
        "signed_scale_error",
        "relative_components_xz",
        "best_possible_rms_under_uniform_scaling",
    ):
        np.testing.assert_allclose(result[key], info[key], rtol=1e-12, atol=1e-15)
    for data in (info, level):
        for depth in comparison.DEPTHS:
            k = "displacement_sample_relative_L2_per_depth"
            np.testing.assert_allclose(
                data[k][depth], result[k][depth], rtol=1e-12, atol=1e-15
            )
        if (
            data["five_percent_verdict"] != result["five_percent_verdict"]
            or data["displacement_sample_relative_L2_limit"] != 0.05
        ):
            raise ValueError("wrong comparison verdict")
    return samples


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("directory", type=Path)
    parser.add_argument("--from-report", type=Path)
    args = parser.parse_args()
    if args.from_report:
        retain(args.from_report, args.directory)
    samples = verify(args.directory)
    print("verified", args.directory, len(samples))
