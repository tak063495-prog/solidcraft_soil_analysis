"""Bound the contact moments through consecutive single-update increments."""

import hashlib
import math
import subprocess
from fractions import Fraction
from functools import cache

import numpy as np
from contact_travel import coefficients
from first_slip import HERE, UNIT, corrected
from normal_rational import basis, split


def build(folder, *, angular=False):
    return compile_program(folder, program(angular=angular))


def program(*, angular=False):
    parts = [
        (HERE / "normal_partial.rs").read_bytes().split(b"fn mul(")[0],
        (HERE / "first_slip.rs.inc")
        .read_bytes()
        .split(b"// Bernstein test functions")[0],
        (HERE / "slip_chain.rs.inc").read_bytes(),
    ]
    if angular:
        prefix, body = parts[-1].split(b"// Bound a nonlinear update", 1)
        _, tail = body.split(b"fn integrate(", 1)
        call = b"leaf(tail, r, level < last)"
        if tail.count(call) != 1:
            raise ValueError("unexpected history integrator")
        parts[-1:] = [
            prefix,
            (HERE / "angular_leaf.rs.inc").read_bytes(),
            b"fn integrate(" + tail.replace(call, b"leaf(tail, r, last - level)"),
        ]
    return b"\n".join(parts).replace(b"\r\n", b"\n")


def compile_program(folder, code):
    source = folder / "chain.rs"
    with source.open("xb") as f:
        f.write(code)
    exe = (folder / "chain.exe").resolve()
    subprocess.run(
        [
            "rustc",
            "--edition=2024",
            "-C",
            "overflow-checks=yes",
            "-O",
            "-A",
            "dead_code",
            source,
            "-o",
            exe,
        ],
        check=True,
    )
    return exe, hashlib.sha256(code).hexdigest()


def controls(v, layout):
    p, d, state = coefficients(v, *layout)
    if state != "compression" or p[:, 2].min() <= 0:
        raise ValueError("expected compression throughout both faces")
    return p * UNIT // d


def validate(blocks, base, last):
    if (
        not 0 <= base <= last <= 20
        or not 1 <= len(blocks) <= 32
        or any(
            b.shape != (2, 3, 15)
            or b.dtype != object
            or b[:, 2].min() < 0
            or any(type(x) is not int or abs(x) > 1 << 60 for x in b.flat)
            for b in blocks
        )
    ):
        raise ValueError("invalid history or depth")


def invoke(exe, paths, base, last):
    text = "".join(
        f"{base} {last} {len(path)} "
        + " ".join(str(x) for b in path for x in b.flat)
        + "\n"
        for path in paths
    )
    result = subprocess.run([exe], input=text.encode(), capture_output=True, check=True)
    rows = []
    for line, path in zip(result.stdout.splitlines(), paths, strict=True):
        visits, error, *v = map(int, line.split())
        if visits < 1 or error < 3 * len(path) or len(v) != 30:
            raise ValueError("malformed moments")
        rows.append((visits, error, np.array(v, object).reshape(2, 15)))
    if len(rows) != len(paths) or result.stderr:
        raise ValueError("incomplete chain")
    return rows


def integrate(exe, blocks, base, last):
    validate(blocks, base, last)
    return invoke(exe, [[b[j] for b in blocks] for j in range(2)], base, last)


@cache
def gain(depth):
    """Bound sqrt(2) times the Euclidean norm of the nodal test vector."""
    if not 0 <= depth <= 5:
        raise ValueError("invalid basis refinement")
    root, m = basis()[0]
    cells = [root]
    for _ in range(depth):
        cells = [op @ cell for cell in cells for op in split()]
    norm2 = max(max((h * h).sum(axis=1)) for h in cells)
    return Fraction(math.isqrt(2 * norm2) + 1, m * 16**depth)


def residual(g, base, rows, layout, last):
    values, unit, coarse, scale = corrected(g, base, rows, layout)
    # The returned error dominates the area mean of the pointwise slip
    # error. This part can use the actual shape function bound. The
    # rounding of moment vectors must still use the full root gain:
    # < 30 per leaf, plus < 30 per restriction transpose. The latter
    # has norm one in the sum of vector norms before the area factor.
    pad = sum(r[1] for r in rows) * gain(4) + 2 * 30 * (last + 1) * gain(0)
    return values, unit, min(coarse, pad * 200000 / (2 * UNIT)), scale
