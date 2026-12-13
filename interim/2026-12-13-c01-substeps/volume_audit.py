"""Separate total volumetric strain from accumulated void update errors."""

import argparse
from pathlib import Path

import numpy as np
from assess import GRID, audit_case, observed, score
from current_audit import compare, replay
from precision_transfer import exceptions
from roots_audit import audit_trace
from uniform import (
    GROUND,
    HERE,
    LEVELS,
    MESH,
    level_dir,
    original,
    path_case,
    read,
    require,
    save,
    sha,
)
from volume_update import verify


def seed():
    reference = read(HERE / "current.json")
    require(
        sha(GROUND) == reference["ground_sha256"]
        and sha(MESH) == reference["mesh_sha256"],
        "different model",
    )
    states = read(GROUND)["initialization"]["geostatic"]["seed"]["states"]
    require(
        {s["void_ratio"] for s in states.values()} == {0.7}, "different initial volume"
    )
    return 0.7


def reconstruct(strain, e0):
    require(
        strain.ndim == 3
        and strain.shape[2] == 6
        and np.isfinite(strain).all()
        and e0 > 0,
        "invalid strain",
    )
    # The stored engineering strain is extension-positive. MC substeps
    # internally change sign before using the compression-positive law.
    return e0 + (1 + e0) * np.expm1(strain[:, :, :3].sum(axis=2))


def geostatic_fields(history):
    require(history.count >= GRID, "unfinished geostatic stage")
    return tuple(history.grid(key, GRID)[:GRID] for key in ("strain", "void"))


def volumes(histories):
    require(len(histories) == 3, "three histories required")
    e0 = seed()
    strain, raw = zip(*(geostatic_fields(h) for h in histories), strict=True)
    rebuilt = [reconstruct(s, e0) for s in strain]
    delta = [a - b for a, b in zip(raw, rebuilt, strict=True)]
    levels = {}
    for n, diff in zip(LEVELS, delta, strict=True):
        require(
            diff.shape == (GRID, 324) and np.isfinite(diff).all(), "incomplete volume"
        )
        i, j = np.unravel_index(np.argmax(np.abs(diff)), diff.shape)
        levels[str(n)] = {
            "points": int(diff.size),
            "norm": float(np.linalg.norm(diff)),
            "max_absolute": float(abs(diff[i, j])),
            "sample": int(i) + 1,
            "point_index": int(j),
        }
    return {
        "stored": observed(*raw),
        "reconstructed": observed(*rebuilt),
        "difference": observed(*delta),
        "levels": levels,
    }


def control(base):
    source = read(HERE / "current.json")["routes"]
    histories = []
    for n in LEVELS:
        left, right = [
            replay(level_dir(base, r, n, True), source[r]["levels"][str(n)])
            for r in ("original", "alternate")
        ]
        require(
            all(
                np.array_equal(a, b)
                for a, b in zip(
                    geostatic_fields(left), geostatic_fields(right), strict=True
                )
            ),
            "different geostatic controls",
        )
        histories.append(left)
    result = volumes(histories)
    require(
        all(
            source["original"]["fields"]["void"]["by_stage"]["geostatic"][k] == v
            for k, v in result["stored"].items()
        ),
        "changed geostatic score",
    )
    return {
        "source_sha256": sha(HERE / "current.json"),
        "identical_routes": True,
        **result,
    }


def measure(base, work, *, validate=verify):
    build = validate(base, work)
    baseline = control(base)
    before = read(HERE / "current.json")["routes"]["original"]
    levels = {}
    comparisons = {}
    histories = []
    for n in LEVELS:
        folder = level_dir(work, "original", n, True)
        trial = path_case("original", n, refine_local=True)
        row, history = audit_case(folder, n, trial, original("original", n))
        key = str(n)
        ref = before["levels"][key]
        require(
            row["input_sha256"] == ref["input_sha256"]
            and row["source_sha256"] == ref["source_sha256"],
            "different control path",
        )
        row["closing_audit"] = audit_trace(folder, row["trace_sha256"])
        comparisons[key] = compare(
            level_dir(base, "original", n, True), folder, ref, row
        )
        histories.append(history)
        levels[key] = row
    summary = score(histories)
    require(build == validate(base, work), "driver changed")
    return {
        "driver_sha256": build["driver_sha256"],
        "material_sha256": build["compiled"]["src/mc.rs"],
        "baseline": baseline,
        "candidate": volumes(histories)
        if min(x.count for x in histories) >= GRID
        else None,
        "levels": levels,
        "comparisons": comparisons,
        "original_exceptions": exceptions(before),
        "observed_exceptions": exceptions(summary),
        **summary,
    }


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("base", type=Path)
    p.add_argument("work", type=Path)
    p.add_argument("output", type=Path)
    p.add_argument("--control-only", action="store_true")
    a = p.parse_args()
    if a.control_only:
        result = control(a.base.resolve())
    else:
        result = measure(a.base.resolve(), a.work.resolve())
    save(a.output, result)
