"""Compare verified held displacements on the 661 original sites, without interpolation."""

import argparse
import json
from pathlib import Path
from tempfile import TemporaryDirectory

import numpy as np
from audit_level import HERE, RECHECK_R500, REFERENCE, comparison, sha
from audit_managed import require
from fine_check import positions
from fine_half import geometry
from fine_history import PAGE as HALF_PAGE
from fine_history import embedded, unpack
from full_check import load_field, measures, verify_record
from retain import check_stages, verify
from secant_path import read

BASE = HERE.parent / "2026-12-13-slope-linear/full-gravity"
PAGE = HERE / "error-change.html"
TEMPLATE = HERE / "error-change.template.html"
HALF = HERE / "fine-half-end.json"
FULL = HERE / "fine-full-end.json"


def errors(target, field, expected):
    """Split mean squared error into mean-vector error and depth scatter per site."""
    require(field.shape == (3, 661, 2), "three planes required")
    samples = dict(zip(comparison.DEPTHS, field, strict=True))
    scores = comparison.displacement_metrics(target, samples)
    require(all(expected[k] == v for k, v in scores.items()), "different scores")
    err = (field - target) * 1e6
    mean = err.mean(axis=0)
    bias = np.square(mean).sum(axis=1)
    scatter = np.square(err - mean).sum(axis=2).mean(axis=0)
    squared = np.square(err).sum(axis=2)
    mse = squared.mean(axis=0)
    np.testing.assert_allclose(bias + scatter, mse, rtol=1e-12, atol=1e-18)
    peak = np.sqrt(squared.max(axis=0))
    gap = np.linalg.norm(field - np.roll(field, 1, axis=0), axis=2).max(axis=0) * 1e6
    scale = np.linalg.norm(target, axis=1).max() * 1e6
    np.testing.assert_allclose(
        [peak.max() / scale, gap.max() / scale],
        [
            scores["maximum_displacement_error_over_reference_max"],
            scores["depth_displacement_variation_over_max"],
        ],
        rtol=1e-12,
        atol=1e-16,
    )
    return {
        "metrics": scores,
        "planes_mm": (field * 1000).tolist(),
        "max_error_um": peak.tolist(),
        "gap_um": gap.tolist(),
        "mean_error_sq_um2": bias.tolist(),
        "scatter_um2": scatter.tolist(),
        "mse_um2": mse.tolist(),
    }


def baseline(target):
    path = BASE / "level.json"
    d = read(path)
    fields = verify(BASE)
    require(
        d["folder"] == RECHECK_R500
        and d["elements"] == 4800
        and d["nodes"] == 9963
        and d["reference_file_sha256"] == sha(REFERENCE),
        "different one-layer source",
    )
    require(set(fields) == set(comparison.DEPTHS), "different samples")
    u = np.array([fields[k] for k in comparison.DEPTHS])
    return {"audit": sha(path), **errors(target, u, d)}


def reflected(target, history, sites):
    last = history["frames"][-1]
    d = read(HALF)
    require(
        history["terminal"]
        and last["source"] == "final"
        and last["progress"] == 1
        and last["audit_sha256"] == sha(HALF)
        and d["reflected_assembly"]["force_passed"] is True,
        "missing verified reflection",
    )
    check_stages(d["front_verification"], 4800)
    u = unpack(last, "displacement_m")[[0, 2, 0]][:, sites]
    return {"audit": sha(HALF), **errors(target, u, d["reflected_diagnostic_only"])}


def independent(target, history, mesh, grid, sites):
    d = read(FULL)
    verify_record(d, "end")
    require(d["full"]["source"]["generation"] == "final", "missing hold")
    u = load_field(FULL, d)
    check = measures(mesh, d["full"], history, u, True)
    require(all(d[k] == v for k, v in check.items()), "changed independent field")
    samples = u[grid[::2, sites]][:, :, [0, 2]]
    return {
        "audit": sha(FULL),
        **errors(target, samples, d["full_displacement_metrics"]),
    }


def build(full=False):
    require(__debug__, "assertions required")
    mesh = geometry()[1]
    ref, grid, sites, _ = positions(mesh)
    history = embedded(HALF_PAGE)
    require(
        np.array_equal(np.array(history["reference"])[sites], np.arange(1, 662))
        and [r[0] for r in ref["nodes"]] == list(range(1, 662)),
        "different node ordering",
    )
    target = np.asarray(ref["displacement_xz_m"])
    cases = {"one": baseline(target), "reflected": reflected(target, history, sites)}
    if full:
        cases["full"] = independent(target, history, mesh, grid, sites)
    return {
        "reference": sha(REFERENCE),
        "xz": [r[1:3] for r in ref["nodes"]],
        "target_mm": (target * 1000).tolist(),
        "cases": cases,
    }


def summary(base, other):
    """Unweighted diagnostics only. Do not change the original acceptance scores."""

    def delta(k):
        return np.subtract(other[k], base[k])

    gap, error = delta("gap_um"), delta("max_error_um")
    change = delta("mse_um2")
    increase = np.flatnonzero(change > 0)
    top = increase[np.argsort(-change[increase], kind="stable")[:10]]
    return {
        "gap_decreased": int(np.count_nonzero(gap < 0)),
        "both_decreased": int(np.count_nonzero((gap < 0) & (error < 0))),
        "gap_down_error_up": int(np.count_nonzero((gap < 0) & (error > 0))),
        "rms_um": {
            key: [float(np.sqrt(np.mean(c[key]))) for c in (base, other)]
            for key in ("mean_error_sq_um2", "scatter_um2", "mse_um2")
        },
        "top_mse_increase_ids": (top + 1).tolist(),
        "share_of_positive_increases": (
            float(change[top].sum() / change[increase].sum()) if top.size else None
        ),
    }


def render(data):
    template = TEMPLATE.read_text(encoding="utf8")
    payload = json.dumps(data, separators=(",", ":"), allow_nan=False)
    require(template.count("@@DATA@@") == 1 and "<" not in payload, "unsafe template")
    return template.replace("@@DATA@@", payload).encode()


def extend(page, data):
    require("full" in data["cases"] and not page.is_symlink(), "full result required")
    old = render({**data, "cases": {k: data["cases"][k] for k in ("one", "reflected")}})
    with TemporaryDirectory(dir=page.parent) as tmp:
        pending = Path(tmp) / "error-change.html"
        raw = render(data)
        pending.write_bytes(raw)
        require(
            page.read_bytes() == old and pending.read_bytes() == raw, "different report"
        )
        pending.replace(page)


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--full", action="store_true")
    cli.add_argument("--output", type=Path, default=PAGE)
    action = cli.add_mutually_exclusive_group()
    action.add_argument("--extend", action="store_true")
    action.add_argument("--check", action="store_true")
    args = cli.parse_args()
    data = build(args.full)
    if args.check:
        require(args.output.read_bytes() == render(data), "different comparison")
    elif args.extend:
        extend(args.output, data)
    else:
        with args.output.open("xb") as stream:
            stream.write(render(data))
    print("661 reference sites checked:", *data["cases"])
    for key, case in data["cases"].items():
        if key != "one":
            print(key, summary(data["cases"]["one"], case))
