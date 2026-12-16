"""Measure whole-load diagnostic Tri6 solutions and replay each by the Rust material."""

import hashlib
import json
import sys
from pathlib import Path

import numpy as np
import plane
from limit_proof import require
from replay import replay

HERE = Path(__file__).resolve().parent
SOURCE = plane.ROOT / "tests/data/griffiths_2d_reference.json"
REFERENCE = "29822140bcfb32da9954d75db23062b65ea28f127630971475ce5c2ab0cb9715"


def sha(file):
    return hashlib.sha256(file.read_bytes()).hexdigest()


def verify(path, n, steps, exe, end=1.0, *, history=False, order=2):
    ref = json.loads(SOURCE.read_bytes())
    encoded = json.dumps(
        ref, sort_keys=True, separators=(",", ":"), allow_nan=False
    ).encode()
    require(
        hashlib.sha256(encoded).hexdigest() == REFERENCE
        and abs(ref["material_reduction_factor"] - 1.35) < 1e-12,
        "different target",
    )
    m = plane.Plane(n, order)
    with np.load(path, allow_pickle=False) as saved:
        for key in ("coords", "cells", "ids", "free"):
            np.testing.assert_array_equal(saved[key], getattr(m, key))
        np.testing.assert_allclose(saved["load"], m.load, rtol=0, atol=1e-12)
        u = saved["u"]
        progress = saved["progress"]
        require(
            np.all(np.isfinite(u))
            and np.all(np.isfinite(progress))
            and np.all(np.isfinite(saved["stress"])),
            "nonfinite history",
        )
        require(
            progress.shape == (len(u), 5)
            and len(u) > 0
            and progress[-1, 0] == end
            and np.max(progress[:, 1]) < 1e-9,
            "incomplete path",
        )
        widths = np.diff(progress[:, 0], prepend=0.0)
        require(widths.min() > 0 and widths.max() <= 1 / steps + 1e-15, "load path")
        prev = np.zeros_like(u[0])
        stress = np.zeros((len(m.w), 4))
        residuals = []
        for row, next_u in zip(progress, u, strict=True):
            v = m.evaluate(next_u - prev, stress, row[0], 1.35, False)
            require(v[0] < 1e-9, "force residual")
            # The solver tests the Newton increment before adding to u.
            # Replaying differences of stored totals loses low bits. Compare
            # both implementations on those same differences at every step.
            residuals.append(v[0])
            np.testing.assert_allclose(v[5], row[3], rtol=0, atol=2e-12)
            stress = v[2]
            prev = next_u
        np.testing.assert_allclose(saved["stress"], stress, rtol=0, atol=1e-8)
        fields = np.stack([m.full(v)[m.ids] for v in u])
        samples = fields[-1]
    audit = replay(exe, path, expected_residuals=residuals)
    audit["max_gap_change_from_saved_totals"] = float(
        np.abs(progress[:, 1] - residuals).max()
    )
    require(
        audit["progress"] == end
        and audit["relative_free_residual"] < 1e-9
        and audit["stress_error_kpa"] < 1e-8
        and audit["reaction_error_kn"] < 1e-6,
        "Rust mismatch",
    )
    if end != 1 or history:
        return audit, progress[:, 0], fields
    peak = np.linalg.norm(m.target, axis=1).max()
    diff = np.linalg.norm(samples - m.target, axis=1)
    return {
        "file": path.name,
        "sha256": sha(path),
        "subdivisions": n,
        "elements": len(m.cells),
        "max_step": 1 / steps,
        "min_step": float(widths.min()),
        "rust": audit,
        "max_strain_increment": float(progress[:, 3].max()),
        "relative_l2": float(np.linalg.norm(diff) / np.linalg.norm(m.target)),
        "relative_max": float(diff.max() / peak),
        "max_node": int(ref["nodes"][diff.argmax()][0]),
    }, samples


def report(root, exe):
    results = {}
    vals = {}
    for steps in [8, 16]:
        for n in (1, 2):
            key = f"sl{n}q2s{steps}"
            row, samples = verify(root / (key + ".npz"), n, steps, exe)
            results[key] = row
            row["quadrature_points"] = 3
            vals[n, steps] = samples
            print(key, row["relative_l2"], row["relative_max"], flush=True)

    file = root / "quad8.npz"
    row, seven = verify(file, 2, 8, exe, order=5)
    with (
        np.load(root / "sl2q2s8.npz", allow_pickle=False) as a,
        np.load(file, allow_pickle=False) as b,
    ):
        for name in ("coords", "cells", "free", "ids", "load", "progress"):
            if name == "progress":
                np.testing.assert_array_equal(a[name][:, 0], b[name][:, 0])
            else:
                np.testing.assert_array_equal(a[name], b[name])
    results["quad8"] = {**row, "quadrature_points": 7}
    delta = vals[2, 8] - seven
    print("quad8", row["relative_l2"], row["relative_max"], flush=True)

    def ratio(a, b):
        return float(np.linalg.norm(vals[a] - vals[b]) / np.linalg.norm(vals[b]))

    return {
        "reference_sha256": REFERENCE,
        "results": results,
        "quadrature_refinement": {
            "relative_l2": float(np.linalg.norm(delta) / np.linalg.norm(seven)),
            "max_mm": float(1000 * np.linalg.norm(delta, axis=1).max()),
            "increments": row["rust"]["increments"],
        },
        "load_refinement": [ratio((n, 8), (n, 16)) for n in (1, 2)],
        "space_refinement": [ratio((1, s), (2, s)) for s in (8, 16)],
    }


if __name__ == "__main__":
    root, exe = map(Path, sys.argv[1:])
    result = report(root, exe)
    (root / "plane.json").write_text(
        json.dumps(result, indent=2, allow_nan=False) + "\n",
        encoding="utf8",
        newline="\n",
    )
