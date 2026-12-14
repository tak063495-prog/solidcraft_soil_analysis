"""Build a standalone 661-node viewer using retained full-gravity audits only."""

import argparse
import json
from pathlib import Path

import numpy as np
from audit_level import (
    AITKEN,
    DEPTH_X,
    H9,
    HERE,
    LEVEL,
    MIRROR,
    PAIRED,
    RECHECK_R500,
    REFERENCE,
    SECANT,
    STRAIGHT,
    comparison,
    sha,
)
from modes import decompose
from retain import verify

NAMES = {
    "xy1-ny1": "1,200 要素",
    LEVEL: "4,800 要素",
    "xy4-ny1": "19,200 要素",
    AITKEN: "4,800 要素・Aitken 診断",
    SECANT: "1,200 要素・変位予測の診断",
    DEPTH_X: "1,200 要素・奥行き面の対角線を変更",
    STRAIGHT: "2,400 要素・奥行き 2 層、同じ向き",
    MIRROR: "2,400 要素・奥行き 2 層、中央面で反転",
    PAIRED: "2,400 要素・奥行き 2 層、積分点も反転",
    H9: "4,800 要素・差分幅 10⁻⁹ 診断",
    RECHECK_R500: "4,800 要素・r500 変位予測の診断",
}
TEMPLATE = HERE / "node-map.html.in"


def extract(path, reference):
    samples = verify(path)
    level = comparison.read(path / "level.json")
    tag = level["folder"]
    if tag not in NAMES or any(
        level.get(k) != v for k, v in comparison.base_report(REFERENCE).items()
    ):
        raise ValueError("wrong reference or unsupported series")
    expected = {
        "xy1-ny1": 1200,
        SECANT: 1200,
        DEPTH_X: 1200,
        STRAIGHT: 2400,
        MIRROR: 2400,
        PAIRED: 2400,
        "xy4-ny1": 19200,
    }.get(tag, 4800)
    if level["elements"] != expected:
        raise ValueError("unexpected element count")
    scores = decompose(reference, samples)
    depth_scores = scores["displacement_sample_relative_L2_per_depth"]
    errors = [depth_scores[k] for k in comparison.DEPTHS]
    if (max(errors) <= 0.05) != (scores["five_percent_verdict"] == "pass"):
        raise ValueError("inconsistent 5 percent comparison")
    values = np.array([samples[k] for k in comparison.DEPTHS], float)
    change = values - reference["displacement_xz_m"]
    spread = np.linalg.norm(values[:, None] - values[None, :], axis=-1)
    left, right, at = (int(i) for i in np.unravel_index(spread.argmax(), spread.shape))
    peak = float(np.linalg.norm(reference["displacement_xz_m"], axis=1).max())
    gap = float(spread[left, right, at])
    for key, observed, limit, passed in (
        (
            "depth_displacement_variation_over_max",
            gap / peak,
            0.01,
            "depth_variation_passed",
        ),
        (
            "maximum_displacement_error_over_reference_max",
            float(np.linalg.norm(change, axis=-1).max()) / peak,
            0.1,
            "maximum_displacement_error_passed",
        ),
    ):
        if not np.isclose(level[key], observed, rtol=1e-12, atol=1e-15) or level[
            passed
        ] != (observed <= limit):
            raise ValueError("inconsistent peak displacement check")
    order = np.argsort(-np.sum(change**2, axis=(0, 2)), kind="stable")[:10]
    if [reference["nodes"][i][0] for i in order] != [
        p["node_id"] for p in scores["top_nodes"]
    ]:
        raise ValueError("different node order")
    return {
        "label": NAMES[tag],
        "id": tag,
        "depthScores": errors,
        "spread": {
            "pair": [left, right],
            "node": at,
            "mm": gap * 1000,
            "ratio": gap / peak,
        },
        "peakError": level["maximum_displacement_error_over_reference_max"],
        "verdict": scores["five_percent_verdict"],
        "solver": level["solver_binary_sha256"],
        "sha256": sha(path / "level.json"),
        "samples": level["samples_sha256"],
        "fields": values.tolist(),
        "rank": order.tolist(),
        "modes": [
            scores[k]
            for k in (
                "signed_scale_error",
                "relative_common_shape",
                "relative_depth_scatter",
                "relative_rms",
            )
        ],
    }


def collect(paths):
    if not __debug__ or not paths:
        raise ValueError("audited levels and Python checks required")
    reference = comparison.load_reference(REFERENCE)
    cases = [extract(path, reference) for path in paths]
    if len({item["id"] for item in cases}) != len(cases):
        raise ValueError("duplicate result")
    nodes = reference["nodes"]
    if [p[0] for p in nodes] != list(range(1, 662)) or len(
        {tuple(p[1:3]) for p in nodes}
    ) != 661:
        raise ValueError("reference node order changed")
    return {
        "xy": [p[1:3] for p in nodes],
        "reference": reference["displacement_xz_m"],
        "referenceSha": sha(REFERENCE),
        "depths": list(comparison.DEPTHS),
        "cases": cases,
    }


def render(data):
    markup = TEMPLATE.read_text(encoding="utf8")
    if markup.count("__DATA__") != 1:
        raise ValueError("invalid map template")
    text = json.dumps(data, ensure_ascii=False, allow_nan=False, separators=(",", ":"))
    return markup.replace("__DATA__", text.replace("<", "\\u003c")).encode("utf8")


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("html", type=Path)
    cli.add_argument("levels", type=Path, nargs="+")
    cli.add_argument("--check", action="store_true")
    args = cli.parse_args()
    content = render(collect(args.levels))
    if args.check:
        if content != args.html.read_bytes():
            raise ValueError("different node map")
    else:
        with args.html.open("xb") as f:
            f.write(content)
