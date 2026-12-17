"""Bound products of block matrices in a fixed signed-center uncertainty set.

Diagnostic for the preflight operators only. This does not verify a force
residual, propagate contact history, or prove invariance of a solution box.
"""

import argparse
import gzip
import json
from math import isqrt
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
SCALE = 10**24
PPB = 10**9


def root(n):
    s = isqrt(n)
    return s + (s * s < n)


def norm(a):
    # 2-by-2 spectral norm from eigenvalues of A^T A, both roots rounded up.
    x, y, z, t = map(int, a.ravel())
    trace = x * x + y * y + z * z + t * t
    return root((trace + root(trace * trace - 4 * (x * t - y * z) ** 2) + 1) // 2)


def split(matrix):
    n = len(matrix) // 2
    return matrix.reshape(n, 2, n, 2).transpose(0, 2, 1, 3)


def norms(center):
    return np.array([[norm(v) for v in row] for row in split(center)], object)


def quantize(c, e, d):
    # Entrywise floor changes a 2x2 block by less than 2 in Frobenius norm.
    # Preserve exact zeros, including blocks outside the sliding region.
    if (
        c.shape != (2 * len(e),) * 2
        or e.shape != (len(e),) * 2
        or d <= 0
        or min(e.flat) < 0
    ):
        raise ValueError("incompatible enclosure")
    center = c // d
    residual = c - center * d
    delta = np.array(
        [[root(sum(v * v for v in a.flat)) for a in row] for row in split(residual)],
        object,
    )
    return center, (e + delta + d - 1) // d


def initial(parts):
    m = np.asarray(parts["center"], object)
    e = np.asarray(parts["radius"], object)
    k, b, d = parts["k"], parts["unit"], parts["den"]
    if (
        m.shape != (25, 100)
        or e.shape != (25, 25)
        or min(k, b, d) <= 0
        or min(e.flat) < 0
        or any(type(v) is not int for a in (m, e) for v in a.flat)
    ):
        raise ValueError("invalid signed data")
    # Stored blocks use input-component then output-component order.
    c = m.reshape(25, 25, 2, 2).transpose(0, 3, 1, 2).reshape(50, 50)
    return quantize(SCALE * k * c, SCALE * 2 * b * k * e, 2 * b * d)


def square(center, radius):
    # Factors may differ within the enclosure. For (C+U)(C+V) bound
    # C V + U C + U V by block norm products, keeping C C signed.
    n = norms(center)
    uncertainty = n @ radius + radius @ n + radius @ radius
    return quantize(center @ center, uncertainty, SCALE)


def certified_weights(op):
    # Candidate positive weights need no convergence assumption. Check every
    # row with the final vector using exact integers and upward rounding.
    v = np.full(len(op), SCALE, object)
    for _ in range(60):
        a = op @ v
        v = a * SCALE // max(1, max(a)) + 1
    worst = max((PPB * (op @ v) + SCALE * v - 1) // (SCALE * v))
    if not np.all(PPB * (op @ v) <= worst * SCALE * v) or min(v) <= 0:
        raise ValueError("invalid majorant")
    return worst, v


def bound(center, radius):
    return certified_weights(norms(center) + radius)[0]


def unit_response(op, load):
    """Bound all block outputs at a fixed point with unit forcing per pair.

    A positive supersolution bounds the Neumann series of this nonnegative
    comparison. Iteration only tightens it. Its final inequality is checked.
    """
    rate, v = certified_weights(op)
    if rate >= PPB:
        return None
    margin = SCALE * v - op @ v
    # Both load and output use SCALE units per unit of forcing.
    factor = max((SCALE * load + margin - 1) // margin)
    x = factor * v
    for _ in range(512):
        y = load + (op @ x + SCALE - 1) // SCALE
        if np.array_equal(x, y):
            break
        x = y
    if min(x) < 0 or not np.all(SCALE * x >= SCALE * load + op @ x):
        raise ValueError("no verified response")
    return x


def report(parts):
    c, e = initial(parts)
    rows = []
    load = np.full(len(e), SCALE, object)
    gains = []
    for power in (1, 2, 4, 8, 16):
        if power > 1:
            c, e = square(c, e)
        upper = bound(c, e)
        rows.append([power, upper])
        op = norms(c) + e
        gain = unit_response(op, load)
        if gain is not None:
            gains.append([power, (max(gain) * 1000 + SCALE - 1) // SCALE])
        # Two consecutive groups of 'power' factors. The first forcing
        # passes through the second group and the second contributes directly.
        load = load + (op @ load + SCALE - 1) // SCALE
    return {
        "old_ppb": parts["baseline"]["signed_upper_ppb"],
        "products_ppb": rows,
        "unit_response_milli": gains,
    }


def run():
    result = {}
    for k in (872, 880, 890):
        for side in ("plus", "minus"):
            name = f"{k}-{side}"
            parts = json.loads(
                gzip.decompress((HERE / f"blocks-{name}.json.gz").read_bytes())
            )
            if parts["baseline"] != json.loads(
                (HERE / f"preflight-{name}.json").read_bytes()
            ):
                raise ValueError("preflight mismatch")
            result[name] = report(parts)
            print(name, result[name])
    return result


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--out", type=Path)
    opt = cli.parse_args()
    table = run()
    if opt.out:
        with opt.out.open("x", encoding="utf8", newline="\n") as f:
            json.dump(table, f, indent=2, allow_nan=False)
            f.write("\n")
    elif table != json.loads((HERE / "products.json").read_bytes()):
        raise ValueError("different product bounds")
