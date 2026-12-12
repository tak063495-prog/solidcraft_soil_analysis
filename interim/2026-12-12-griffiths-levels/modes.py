"""Separate common displacement scale, common shape, and through-depth differences."""

import argparse
import gzip
import json
from pathlib import Path

import numpy as np

from audit_level import comparison, sha, REFERENCE, ROOT


def decompose(reference, fields):
    target = np.asarray(reference["displacement_xz_m"], float)
    metrics = comparison.displacement_metrics(target, fields)
    stack = np.stack([np.asarray(fields[k], float) for k in comparison.DEPTHS])
    delta = stack - target
    average = delta.mean(axis=0)
    sq_norm = float((target * target).sum())
    coefficient = float((target * average).sum()) / sq_norm
    shape = average - coefficient * target
    spread = delta - average
    rms2 = float((delta**2).sum()) / (len(stack) * sq_norm)
    shape2 = float((shape**2).sum()) / sq_norm
    spread2 = float((spread**2).sum()) / (len(stack) * sq_norm)
    axis2 = (delta**2).sum(axis=(0, 1)) / (len(stack) * sq_norm)
    per_node = (delta**2).sum(axis=(0, 2)) / (len(stack) * sq_norm)
    by_depth = list(metrics["displacement_sample_relative_L2_per_depth"].values())
    for value in [
        coefficient**2 + shape2 + spread2,
        axis2.sum(),
        per_node.sum(),
        np.mean(np.square(by_depth)),
    ]:
        np.testing.assert_allclose(value, rms2, rtol=1e-12, atol=1e-28)
    # Lower bound for the largest of the three relative norms after multiplying
    # the entire 3D field by any common scalar. No correction is actually used.
    native_norm = float((stack**2).sum())
    optimum = float((stack * target).sum()) / native_norm if native_norm else 0.0
    minimum = float(
        np.linalg.norm(stack * optimum - target) / np.sqrt(len(stack) * sq_norm)
    )
    maximum = float(max(by_depth))
    if not np.isfinite([minimum, coefficient, rms2]).all() or minimum > maximum + 1e-13:
        raise ValueError("invalid projection")
    ranked = []
    for index in np.argsort(-per_node, kind="stable")[:10]:
        point = reference["nodes"][index]
        ranked.append(
            dict(
                node_id=point[0],
                x_m=point[1],
                z_m=point[2],
                average_error_xz_m=average[index].tolist(),
                squared_relative_contribution=float(per_node[index]),
            )
        )
    return dict(
        **metrics,
        relative_rms=float(np.sqrt(rms2)),
        signed_scale_error=coefficient,
        relative_common_shape=float(np.sqrt(shape2)),
        relative_depth_scatter=float(np.sqrt(spread2)),
        relative_components_xz=np.sqrt(axis2).tolist(),
        best_possible_rms_under_uniform_scaling=minimum,
        top_nodes=ranked,
    )


def archives():
    reference = comparison.load_reference(REFERENCE)
    result = []
    for name, expected in comparison.ARCHIVES.items():
        data = comparison.read(ROOT / name)
        if (
            comparison.digest(data) != expected
            or data["source2d_u_xz_m"] != reference["displacement_xz_m"]
        ):
            raise ValueError("archived field or reference changed")
        item = decompose(reference, data["native3d_u_xz_m"])
        result.append(dict(source=name, source_content_sha256=expected, **item))
    return dict(
        **comparison.base_report(REFERENCE),
        archived_cases=result,
        continuum_verdict="indeterminate",
    )


def inspect_level(directory):
    row = comparison.read(directory / "level.json")
    if (
        row.get("schema") != "griffiths-level-diagnostic/1"
        or row.get("complete_series_evaluated") is not False
        or row.get("independent_audit_passed") is not True
    ):
        raise ValueError("expected a single audited level")
    reference = comparison.load_reference(REFERENCE)
    if row["reduction"] != reference["material_reduction_factor"] or any(
        row[k] != v for k, v in comparison.base_report(REFERENCE).items()
    ):
        raise ValueError("wrong reference or unsupported claim")
    path = directory / "samples.json.gz"
    if (
        sha(path) != row["samples_sha256"]
        or sha(directory / "audit.log") != row["audit_sha256"]
    ):
        raise ValueError("samples or audit log changed")
    with gzip.open(path, "rt") as f:
        fields = json.load(f)
    result = decompose(reference, fields)
    for key in comparison.displacement_metrics(reference["displacement_xz_m"], fields):
        a, b = row[key], result[key]
        if isinstance(b, dict):
            if set(a) != set(b):
                raise ValueError("different sample depths")
            for depth in a:
                np.testing.assert_allclose(a[depth], b[depth], atol=1e-15, rtol=1e-12)
        elif isinstance(b, float):
            np.testing.assert_allclose(a, b, atol=1e-15, rtol=1e-12)
        elif type(a) != type(b) or a != b:
            raise ValueError("comparison changed")
    return dict(
        folder=row["folder"], level_sha256=sha(directory / "level.json"), **result
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("output", type=Path)
    parser.add_argument("--level", type=Path)
    args = parser.parse_args()
    report = inspect_level(args.level) if args.level else archives()
    with args.output.open("x", encoding="utf8", newline="\n") as f:
        print(json.dumps(report, indent=2, allow_nan=False), file=f)
