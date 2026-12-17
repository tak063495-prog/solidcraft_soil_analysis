"""Check preconditioned tangential force enclosures with integer arithmetic.

For any derivative C + D (block norms of D bounded by E), apply a fixed
left multiplier P to the fixed-point residual. Floating point is only
used to suggest P. No numerical inverse or eigenvalue is trusted.
"""

import argparse
import gzip
import hashlib
import json
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
ARCHIVE = HERE.parent / "2026-12-17-rc2"
sys.path.insert(0, str(ARCHIVE))
from products import PPB, SCALE, certified_weights, initial, norms, unit_response


def up(a):
    return (a + SCALE - 1) // SCALE


def check_array(a, n, shape, *, positive=False):
    if (
        n < 1
        or a.shape != shape
        or a.dtype != object
        or any(type(v) is not int for v in a.flat)
        or (positive and min(a.flat) < 0)
    ):
        raise ValueError("invalid integer block enclosure")


def suggest(a):
    # Quantize first, then improve once by integer Newton-Schulz.
    f = np.linalg.inv(a.astype(float) / float(SCALE))
    if not np.isfinite(f).all():
        raise ValueError("no finite preconditioner")
    p = np.array(
        [[round(float(x) * PPB) * (SCALE // PPB) for x in row] for row in f], object
    )
    return 2 * p - up(up(p @ a) @ p)


def compare(center, error, p):
    n = len(error)
    check_array(error, n, (n, n), positive=True)
    for m in (center, p):
        check_array(m, n, (2 * n, 2 * n))
    eye = np.eye(2 * n, dtype=int).astype(object) * SCALE
    left = norms(p)
    # Keep the signed cancellation until after the exact multiplication.
    defect = norms(SCALE * eye - p @ (eye - center))
    return up(defect + left @ error), left


def enclosure(center, error, load):
    """Return a verified block box for either global force convention.

    Each sign gets its own multiplier and invariant box. The maximum is
    only used to bound the two possible solutions, never as a new invariant
    box. Existence for the nonlinear problem additionally requires checking
    the entire displacement neighborhood and the actual forcing.
    """
    n = len(error)
    check_array(load, n, (n,), positive=True)
    eye = np.eye(2 * n, dtype=int).astype(object) * SCALE
    result = []
    for sign in (1, -1):
        c = sign * center
        p = suggest(eye - c)
        op, left = compare(c, error, p)
        rate, _ = certified_weights(op)
        if rate >= PPB:
            raise ValueError("unproved contraction")
        # Even D=0 gives ||I-P(I-C)||<1, so P is nonsingular.
        rhs = up(left @ load)
        box = unit_response(op, rhs)
        if box is None or np.any(SCALE * box < left @ load + op @ box):
            raise ValueError("failed invariant box check")
        result.append((rate, box))
    return max(x[0] for x in result), np.maximum(result[0][1], result[1][1])


def block_data(step, side):
    name = f"{step}-{side}"
    archive = ARCHIVE / f"blocks-{name}.json.gz"
    data = json.loads(gzip.decompress(archive.read_bytes()))
    baseline = data["baseline"]
    if (
        baseline != json.loads((ARCHIVE / f"preflight-{name}.json").read_bytes())
        or (baseline["step"], baseline["side"]) != (step, side)
        or any(type(data[k]) is not int for k in ("k", "unit", "den"))
    ):
        raise ValueError("different preflight")
    return initial(data), baseline, hashlib.sha256(archive.read_bytes()).hexdigest()


def report():
    table = {}
    for j in (872, 880, 890):
        for side in ("plus", "minus"):
            (center, error), meta, digest = block_data(j, side)
            rate, box = enclosure(center, error, np.full(25, SCALE, object))
            row = {
                "sha256": digest,
                "direct_ppb": meta["signed_upper_ppb"],
                "preconditioned_ppb": rate,
                "unit_response_milli": up(1000 * max(box)),
            }
            table[f"{j}-{side}"] = row
            print(j, side, rate, row["unit_response_milli"])
    return table


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--out", type=Path)
    opt = cli.parse_args()
    rows = report()
    if opt.out:
        with opt.out.open("x", encoding="utf8", newline="\n") as f:
            json.dump(rows, f, indent=2, allow_nan=False)
            f.write("\n")
    elif rows != json.loads((HERE / "inverse.json").read_bytes()):
        raise ValueError("different bounds")
