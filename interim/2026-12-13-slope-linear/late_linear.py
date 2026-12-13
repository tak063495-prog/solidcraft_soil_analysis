"""Independent sparse direct control of the saved tenth tangent, with exact dot products."""

import argparse
import hashlib
import json
import math
from pathlib import Path

import numpy as np
import scipy
from compare import events, load, require
from late_switch_audit import ORIGINAL
from recheck_audit import write
from retain_audit import normalized
from scipy.sparse import csr_matrix
from scipy.sparse.linalg import splu

DIM = 19320
NNZ = 861944
UNITS = 10**18


def read_system(raw, n=DIM, nz=NNZ):
    """Rows, columns, entries and RHS, little-endian 64-bit words."""
    require(len(raw) == 8 * (2 * n + 1 + 2 * nz), "wrong CSR size")
    index = np.frombuffer(raw, dtype="<u8", count=n + 1 + nz)
    rows, cols = index[: n + 1], index[n + 1 :]
    require(
        rows[0] == 0
        and rows[-1] == nz
        and np.all(rows[1:] > rows[:-1])
        and cols.max() < n,
        "invalid CSR index",
    )
    data = np.frombuffer(raw, dtype="<f8", offset=8 * len(index))
    require(np.isfinite(data).all() and np.any(data[nz:]), "nonfinite or zero RHS")
    a = csr_matrix(
        (data[:nz], cols.astype(np.int32), rows.astype(np.int32)), shape=(n, n)
    )
    require(
        a.has_canonical_format and np.all(a.diagonal() != 0),
        "incomplete or repeated column",
    )
    return a, data[nz:]


def integer(v):
    """Represent a finite binary64 vector as exact integers times two to a common power."""
    require(np.isfinite(v).all(), "nonfinite number")
    mantissa, exp = np.frexp(v)
    nz = mantissa != 0
    smallest = int(exp[nz].min()) if nz.any() else 0
    shifts = np.where(nz, exp - smallest, 0).astype(object)
    return np.left_shift(
        np.ldexp(mantissa, 53).astype(np.int64).astype(object), shifts
    ), smallest - 53


def exact(a, b, x):
    """Return exact rational squared norms and the residual rounded only at output."""
    require(
        a.shape == (len(b), len(x))
        and a.has_canonical_format
        and np.all(np.diff(a.indptr) > 0),
        "incompatible system",
    )
    c, pc = integer(a.data)
    y, py = integer(x)
    h, ph = integer(b)
    power = min(ph, pc + py)
    ax = np.add.reduceat(c * y[a.indices], a.indptr[:-1])
    rhs = h * (1 << (ph - power))
    error = rhs - ax * (1 << (pc + py - power))
    rr = sum(t * t for t in error)
    bb = sum(t * t for t in rhs)
    require(bb > 0, "zero RHS")
    if power < 0:
        residual = np.array([int(t) / (1 << (-power)) for t in error])
    else:
        residual = np.array([float(int(t) << power) for t in error])
    require(np.isfinite(residual).all(), "residual overflow")
    return rr, bb, residual


def assess(a, b, x):
    rr, bb, delta = exact(a, b, x)
    floor = math.isqrt((rr * UNITS**2) // bb)
    return {
        "lower_1e-18": floor,
        "upper_1e-18": floor + int(floor**2 * bb < rr * UNITS**2),
        "within_1e-10": rr * 10**20 <= bb,
        "double_ratio": float(np.linalg.norm(b - a @ x) / np.linalg.norm(b)),
        "solution_sha256": hashlib.sha256(x.astype("<f8").tobytes()).hexdigest(),
        "peak_component": float(np.max(abs(x))),
    }, delta


def solve(a, b):
    lu = splu(
        a.tocsc(),
        permc_spec="COLAMD",
        diag_pivot_thresh=1.0,
        options={"Equil": False, "IterRefine": "NOREFINE"},
    )
    x = lu.solve(b)
    samples = []
    for iteration in range(3):
        result, r = assess(a, b, x)
        samples.append({"refinements": iteration, **result})
        if iteration < 2:
            x = x + lu.solve(r)
    return {
        "scipy": scipy.__version__,
        "numpy": np.__version__,
        "l_nnz": lu.L.nnz,
        "u_nnz": lu.U.nnz,
        "shape": list(a.shape),
        "nnz": a.nnz,
        "samples": samples,
    }


def inputs(work, job, *, refined=False):
    import late_matrix
    import late_switch

    late_switch.validate(job)
    build = late_matrix.check(work, refined=refined)
    require(build == load(work / "build.json"), "changed build")
    original = [e["progress"] for e in events(job / "progress.jsonl")[-21:]]
    # The file may still be receiving later solves. Only the published prefix
    # up to Newton index 9 is needed to bind this particular system.
    with (work / (late_matrix.MODE + ".jsonl")).open("rb") as f:
        first = [json.loads(next(f)) for _ in range(21)]
    require(
        [normalized(e) for e in original[:-1]] == [normalized(e) for e in first[1:]]
        and [e["linear_solve"]["iterations"] for e in original if e["linear_solve"]]
        == ORIGINAL,
        "unmatched prefix",
    )
    from late_switch_audit import PARENT, verified_settings

    require(
        first[0]
        == {
            "binary": build["binary"],
            "input": late_switch.FAILED,
            "mode": late_matrix.MODE,
            "parent": PARENT,
            "kind": "source",
            "ordering": "natural",
            "settings": verified_settings(
                load(job / "inputs/case.json")["settings"], True
            ),
        },
        "bad settings",
    )
    if refined:
        from experiment import replay
        from refine_restart import DIGEST

        require(replay.sha(work / "tenth.bin") == DIGEST, "different tenth solve")
    return build


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    for name in ("job", "work", "output"):
        cli.add_argument(name, type=Path)
    cli.add_argument("--check", action="store_true")
    cli.add_argument("--refined", action="store_true")
    args = cli.parse_args()
    build = inputs(args.work, args.job, refined=args.refined)
    data = (args.work / "tenth.bin").read_bytes()
    result = solve(*read_system(data))
    result.update(
        matrix_rhs_sha256=hashlib.sha256(data).hexdigest(),
        input=build["input"],
        binary=build["binary"],
    )
    write(
        args.output,
        (json.dumps(result, indent=2, allow_nan=False) + "\n").encode(),
        args.check,
    )
    print(result)
