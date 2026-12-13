"""Rotate the P9 and P20 point inputs without changing their integration policy."""

import argparse
import hashlib
import json
from pathlib import Path

import numpy as np
from batch import (
    HERE,
    ORDER,
    PC,
    PLASTIC,
    STRESS,
    check,
    encode,
    require,
    run,
    save,
    scaled,
    sha,
)
from doubling_tangents import data

ROTATIONS = {
    "cycle": np.eye(3)[[1, 2, 0]],
    "oblique": np.array([[1, 2, 2], [2, 1, -2], [-2, 2, -1]], dtype=float) / 3,
}
PAIRS = [(0, 0), (1, 1), (2, 2), (0, 1), (1, 2), (2, 0)]


def transform(rotation, engineering):
    require(
        rotation.shape == (3, 3)
        and np.allclose(rotation.T @ rotation, np.eye(3), rtol=0, atol=1e-15)
        and np.linalg.det(rotation) > 0,
        "expected proper rotation",
    )
    basis = np.zeros((6, 3, 3))
    for k, (i, j) in enumerate(PAIRS):
        basis[k, i, j] = basis[k, j, i] = 0.5 if engineering and i != j else 1.0
    transformed = rotation @ basis @ rotation.T
    return np.stack(
        [transformed[:, i, j] * (2 if engineering and i != j else 1) for i, j in PAIRS]
    )


def rotated(item, stress, strain):
    old = item["state"]
    state = old | {
        STRESS: (stress @ old[STRESS]).tolist(),
        PLASTIC: (strain @ old[PLASTIC]).tolist(),
    }
    return item | {"state": state, "strain": (strain @ item["strain"]).tolist()}


def compare(cases, inputs, baseline, results, stress, strain):
    require(
        np.allclose(stress.T @ strain, np.eye(6), rtol=0, atol=2e-15),
        "nonconjugate maps",
    )
    summary = {
        "total": len(cases),
        "both_success": 0,
        "both_failed": 0,
        "changed": [],
        "plastic_count_changes": [],
    }
    peaks = {}

    def add(name, expected, actual, key):
        diff = np.linalg.norm(np.asarray(expected) - actual)
        ratio = float(diff / max(np.linalg.norm(expected), 1e-30))
        require(np.isfinite(ratio), "invalid rotated comparison")
        if name not in peaks or ratio > peaks[name]["relative"]:
            peaks[name] = {"relative": ratio, "absolute": float(diff), "id": key}

    for item, case, a, b in zip(cases, inputs, baseline, results, strict=True):
        key = item["id"]
        if a["error"] or b["error"]:
            if a["error"] == b["error"]:
                summary["both_failed"] += 1
            else:
                summary["changed"].append(
                    {
                        "id": key,
                        "point": item["point"],
                        "base": a["error"],
                        "rotated": b["error"],
                    }
                )
            continue
        summary["both_success"] += 1
        if a["update"]["plastic_substeps"] != b["update"]["plastic_substeps"]:
            summary["plastic_count_changes"].append(key)
        u, v = a["update"]["state"], b["update"]["state"]
        add("stress", stress @ u[STRESS], v[STRESS], key)
        for field in (PC, "void_ratio"):
            add(field, u[field], v[field], key)
        # Subtract old plastic strains in each frame so a large common parent
        # cannot conceal an inconsistent update.
        add(
            "plastic_increment",
            strain @ (np.array(u[PLASTIC]) - item["state"][PLASTIC]),
            np.array(v[PLASTIC]) - case["state"][PLASTIC],
            key,
        )
        # A column-major 6x6 tangent maps engineering strain to stress.
        # T_stress.T is the inverse engineering-strain transformation.
        c, d = (np.asarray(r[ORDER]).reshape(6, 6, order="F") for r in (a, b))
        add("tangent", stress @ c @ stress.T, d, key)
        add(
            "work",
            np.dot(u[STRESS], item["strain"]),
            np.dot(v[STRESS], case["strain"]),
            key,
        )
    return summary | {"maxima": peaks}


def measure(batch, entry, work, exe):
    binary = json.loads((HERE / "comparison.json").read_bytes())["manifest"]["binary"]
    if exe is not None:
        require(sha(exe) == binary, "wrong binary")
        work.mkdir()
    summary = {
        "binary_sha256": binary,
        "rotations": {k: v.tolist() for k, v in ROTATIONS.items()},
    }
    for name, (calls, levels) in data(batch, entry).items():
        summary[name] = {}
        for f in (1, 16):
            cases = scaled(calls, f)
            group = {}
            for label, q in ROTATIONS.items():
                stress, strain = (transform(q, x) for x in (False, True))
                items = [rotated(x, stress, strain) for x in cases]
                payload = "".join(encode(x) + "\n" for x in items).encode()
                digest = hashlib.sha256(payload).hexdigest()
                path = work / f"{name}-{f}-{label}.jsonl"
                if exe is not None:
                    require(
                        not (work / "stop").exists() and sha(exe) == binary,
                        "stopped or changed binary",
                    )
                    raw, request = run(exe, items)
                    require(request == digest and sha(exe) == binary, "changed run")
                    with path.open("xb") as out:
                        out.write(raw)
                results = check(items, path.read_bytes())
                row = compare(cases, items, levels[f], results, stress, strain)
                group[label] = {
                    "inputs_sha256": digest,
                    "outputs_sha256": sha(path),
                    **row,
                }
                print(
                    name,
                    f,
                    label,
                    row["both_success"],
                    row["both_failed"],
                    len(row["changed"]),
                    row["maxima"]["tangent"]["relative"],
                )
            summary[name][str(f)] = group
    return summary


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    for field in ("batch", "entry", "work", "output"):
        cli.add_argument(field, type=Path)
    options = cli.add_mutually_exclusive_group(required=True)
    options.add_argument("--run", type=Path)
    options.add_argument("--check", action="store_true")
    args = cli.parse_args()
    result = measure(args.batch, args.entry, args.work, args.run)
    if args.check:
        require(
            json.loads(args.output.read_bytes()) == result, "different rotation study"
        )
    else:
        save(args.output, result)
