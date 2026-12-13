"""Measure attainable binary64 residuals without changing GMRES or its verdict."""

import argparse
import hashlib
import json
from pathlib import Path

import numpy as np
import scipy
from compare import events, load, require
from experiment import HERE
from late_linear import assess, read_system
from recheck_audit import write
from scipy.sparse.linalg import splu


def sweep(columns, x, residual, *, reverse):
    """One Gauss-Seidel sweep on residual norm, without forming A^T A."""
    require(
        columns.format == "csc"
        and columns.has_canonical_format
        and columns.shape == (len(residual), len(x))
        and x.dtype == residual.dtype == np.float64
        and np.isfinite(x).all()
        and np.isfinite(residual).all(),
        "invalid coordinate sweep",
    )
    y = x.copy()
    r = residual.copy()
    indices = range(len(x) - 1, -1, -1) if reverse else range(len(x))
    with np.errstate(over="raise", divide="raise", invalid="raise"):
        for j in indices:
            start, stop = columns.indptr[j : j + 2]
            rows = columns.indices[start:stop]
            v = columns.data[start:stop]
            scale = np.dot(v, v)
            require(0 < scale < float("inf"), "zero or nonfinite column norm")
            # The nearest representable coordinate minimizes the local quadratic.
            # Propagate only the part of the step retained after rounding.
            y[j] += np.dot(v, r[rows]) / scale
            change = y[j] - x[j]
            if change != 0.0:
                r[rows] -= v * change
    require(np.isfinite(y).all(), "nonfinite correction")
    return y


def control(a, b, solution=None):
    columns = a.tocsc()
    samples = []

    def observe(label, x):
        result, r = assess(a, b, x)
        samples.append({"method": label, **result})
        return r

    if solution is None:
        factor = splu(
            columns,
            permc_spec="COLAMD",
            diag_pivot_thresh=1.0,
            options={"Equil": False, "IterRefine": "NOREFINE"},
        )
        x = factor.solve(b)
        residual = observe("direct", x)
        for i in (1, 2):
            x = x + factor.solve(residual)
            residual = observe(f"refinement_{i}", x)
    else:
        x = solution
        residual = observe("gmres", x)
    for reverse in (False, True):
        updated = sweep(columns, x, residual, reverse=reverse)
        residual = observe("backward" if reverse else "forward", updated)
        samples[-1]["coordinates_changed"] = int(np.count_nonzero(updated != x))
        x = updated
    return {
        "scipy": scipy.__version__,
        "numpy": np.__version__,
        "shape": list(a.shape),
        "nnz": a.nnz,
        "samples": samples,
    }


def tenth(work):
    receipt = load(HERE / "compensated-library.json")
    raw = (work / "tenth.bin").read_bytes()
    answer = (work / "correction.bin").read_bytes()
    require(
        hashlib.sha256(raw).hexdigest() == receipt["matrix_rhs_sha256"]
        and hashlib.sha256(answer).hexdigest()
        == receipt["verification"]["solution_sha256"],
        "changed system or answer",
    )
    result = control(*read_system(raw), np.frombuffer(answer, dtype="<f8"))
    require(
        result["samples"][0] == {"method": "gmres", **receipt["verification"]},
        "different production answer",
    )
    return {"matrix_rhs_sha256": receipt["matrix_rhs_sha256"], **result}


def third(work, job, case):
    import late_switch
    import third_system
    import wider_audit

    late_switch.validate(job)
    build = third_system.check(work)
    require(build == load(work / "build.json"), "different capture")
    settings = load(job / "inputs/case.json")["settings"]
    managed = wider_audit.inputs(case, settings)
    reference = wider_audit.controls(
        [e["progress"] for e in events(job / "progress.jsonl")]
    )
    prefix = wider_audit.compare(
        events(work / "wider.jsonl"), reference, settings, build["binary"], prefix=True
    )
    raw = (work / "third.bin").read_bytes()
    return {
        "matrix_rhs_sha256": hashlib.sha256(raw).hexdigest(),
        "managed_job": managed,
        "extractor": build["binary"],
        "instrumented_linalg": build["files"]["src/linalg.rs"],
        **prefix,
        **control(*read_system(raw)),
    }


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("work", type=Path)
    cli.add_argument("output", type=Path)
    cli.add_argument(
        "--third", nargs=2, type=Path, metavar=("FAILED_JOB", "PREPARED_JOB")
    )
    cli.add_argument("--check", action="store_true")
    args = cli.parse_args()
    result = third(args.work, *args.third) if args.third else tenth(args.work)
    write(
        args.output,
        (json.dumps(result, indent=2, allow_nan=False) + "\n").encode(),
        args.check,
    )
    for item in result["samples"]:
        print(
            item["method"],
            item["double_ratio"],
            item["upper_1e-18"],
            item.get("coordinates_changed"),
        )
