"""Follow the same correction direction in three nonsymmetric tangent systems."""

import argparse
import json
from pathlib import Path

import numpy as np
from compare import load, require
from experiment import HERE, replay
from late_linear import read_system
from recheck_audit import write
from scipy.sparse.linalg import splu
from step_directions import TRIALS


def unit(z):
    length = np.linalg.norm(z)
    require(0 < length < np.inf, "invalid orientation")
    return z / length


def factor(a):
    return splu(
        a.tocsc(),
        permc_spec="COLAMD",
        diag_pivot_thresh=1.0,
        options={"Equil": False, "IterRefine": "NOREFINE"},
    )


def iterate(a, x, reference, *, decomposition=None):
    lu = factor(a) if decomposition is None else decomposition
    v = unit(x)
    if v @ reference < 0:
        v = -v
    snapshots = []
    for k in range(5):
        u = unit(lu.solve(v, trans="T"))
        y = lu.solve(u)
        v = unit(y)
        sigma = 1 / np.linalg.norm(y)
        forward = float(np.linalg.norm(a @ v - sigma * u))
        adjoint = float(np.linalg.norm(a.T @ u - sigma * v))
        snapshots.append(
            {
                "step": k + 1,
                "sigma_kn_m": float(sigma),
                "right_relative": forward / float(sigma),
                "left_relative": adjoint / float(sigma),
                "candidate_cosine": float(v @ unit(x)),
            }
        )
    return snapshots, v, u


def collect(folders):
    values = {}
    left = []
    right = []
    rhs = []
    reference = None
    for label, path in zip(TRIALS, folders, strict=True):
        evidence = load(HERE / label / "summary.json")
        item = evidence["interventions"][-1]
        require(not item["used"] and item["target"] == 4069 / 4096, "wrong candidate")
        name = path / f"probe-{item['solve']}-system.bin"
        vector = path / f"probe-{item['solve']}-final.bin"
        require(
            replay.sha(name) == item["matrix_rhs_sha256"]
            and replay.sha(vector) == item["final"]["solution_sha256"],
            "system or candidate changed",
        )
        a, b = read_system(name.read_bytes())
        x = np.fromfile(vector, dtype="<f8")
        if reference is None:
            reference = unit(x)
        samples, v, u = iterate(a, x, reference)
        require(
            v @ reference > 0
            and abs(v @ unit(x)) > 0.99
            and max(samples[-1][key] for key in ("right_relative", "left_relative"))
            < 1e-4,
            "unresolved singular pair",
        )
        right.append(v)
        left.append(u)
        rhs.append(unit(b))
        values[label] = {
            "solve": item["solve"],
            "matrix_rhs": replay.sha(name),
            "frobenius_kn_m": float(np.linalg.norm(a.data)),
            "projected_load_kn": float(u @ b),
            "projected_correction_m": float(v @ x),
            "samples": samples,
        }
        print(label, samples[-1], flush=True)

    def cos(rows):
        vectors = np.stack(rows)
        return (vectors @ vectors.T).tolist()

    return {
        "systems": values,
        "right_cosines": cos(right),
        "left_cosines": cos(left),
        "load_cosines": cos(rhs),
    }


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("folders", type=Path, nargs=3)
    cli.add_argument("output", type=Path)
    cli.add_argument("--check", action="store_true")
    args = cli.parse_args()
    result = collect(args.folders)
    write(
        args.output,
        (json.dumps(result, allow_nan=False, indent=2) + "\n").encode(),
        args.check,
    )
    print(result["left_cosines"])
