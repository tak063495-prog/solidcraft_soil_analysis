"""Enclose both tangential nodal forces at C-02's first nonzero slip (step 830)."""

import argparse
import hashlib
import math
import subprocess
from fractions import Fraction
from pathlib import Path
from tempfile import TemporaryDirectory

import numpy as np
from contact_travel import coefficients
from face_balance import (
    DEPTHS,
    HASHES,
    HERE,
    check_layout,
    digest,
    geometry,
    load,
    records,
    sources,
    write,
)
from face_balance import OUT as BALANCE
from face_elastic import PIN
from face_equilibrium import LIMIT, integers, interface, product
from normal_rational import basis
from stick_prefix import cone

SOURCE = HERE / "first_slip.rs.inc"
OUT = HERE / "contact-travel" / "first-slip.json"
UNIT = 1 << 70
ATTO = 10**18
STEP = 830


def build(folder):
    base = (HERE / "normal_partial.rs").read_bytes().split(b"fn mul(")[0]
    code = (base + SOURCE.read_bytes()).replace(b"\r\n", b"\n")
    path = folder / "first.rs"
    with path.open("xb") as f:
        f.write(code)
    exe = (folder / "first.exe").resolve()
    subprocess.run(
        [
            "rustc",
            "--edition=2024",
            "-O",
            "-C",
            "overflow-checks=yes",
            "-A",
            "dead_code",
            path,
            "-o",
            exe,
        ],
        check=True,
    )
    return exe, hashlib.sha256(code).hexdigest()


def moments(exe, c, depth):
    if not (
        0 <= depth <= 15
        and c.shape == (2, 3, 15)
        and c.dtype == object
        and all(type(v) is int and abs(v) <= 1 << 60 for v in c.flat)
        and c[:, 2].min() >= 0
    ):
        raise ValueError("invalid compressed face")
    data = "".join(str(depth) + " " + " ".join(map(str, f.flat)) + "\n" for f in c)
    result = subprocess.run([exe], input=data.encode(), capture_output=True, check=True)
    rows = []
    for line in result.stdout.splitlines():
        visits, error, *m = map(int, line.split())
        if visits < 1 or error < 3 or len(m) != 30:
            raise ValueError("invalid projected moments")
        rows.append((visits, error, np.array(m, object).reshape(2, 15)))
    if len(rows) != 2 or result.stderr:
        raise ValueError("expected two triangle estimates")
    return rows


def path_pair(previous, current, layout):
    a, d, _ = coefficients(previous, *layout)
    b, e, kind = coefficients(current, *layout)
    if (
        cone(a)[0] != "inside"
        or cone(b)[0] != "outside"
        or kind != "compression"
        or b[:, 2].min() <= 0
    ):
        raise ValueError("wrong onset")
    # Bernstein convex hull of the vector increment. The width is 50 micrometres.
    delta = b * d - a * e
    if int((delta * delta).sum(axis=1).max()) * 20000**2 >= (d * e) ** 2:
        raise ValueError("more than one material step")
    return b * UNIT // e


def dual(rows, ix):
    # Area 1/2 per face. Frobenius bound for the paired vector of free nodal loads.
    root, m = basis()[0]
    gain = 1 + math.isqrt(2 * max(sum(x * x for x in row) for row in root))
    q = 2 * m * UNIT
    center = np.zeros((25, 2), object)
    radius = 0
    for (_, error, values), indices in zip(rows, ix, strict=True):
        np.add.at(center, indices, (values @ root).T * 200000)
        radius += error * gain * 200000
    return center, q, Fraction(radius, q)


def sticking(g, k, layout, v):
    free = np.isnan(g.constraint)
    dofs, local, q = interface(*layout)
    if not free[dofs].all() or free.sum() != 600:
        raise ValueError("unexpected constrained contact nodes")
    u, h = integers(v)
    a, d = k
    ku = product(a, u[:, None])[:, 0]
    forces, f = integers(np.stack([g.initial, g.load]))
    scale = Fraction(forces[1] @ forces[1], f * f)
    if scale < 1:
        raise ValueError("unexpected reference load")
    t = math.lcm(d * h, h * q, f)
    residual = ku * (t // (d * h)) + (forces[0] - forces[1]) * (t // f)
    residual[dofs] += (local @ u[dofs]) * (t // (h * q))
    return residual.reshape(250, 3), t, scale


def corrected(g, base, rows, layout):
    ids, other, ix = layout
    center, q, radius = dual(rows, ix)
    r, t, scale = base
    x = r * q
    x[ids, :2] -= t * center
    x[other, :2] += t * center
    values = x.ravel()[np.isnan(g.constraint)]
    return values, t * q, radius, scale


def enclose(g, base, rows, layout):
    values, unit, radius, scale = corrected(g, base, rows, layout)
    square = Fraction(values @ values, unit**2) / scale
    error = radius**2 / scale
    return interval(square, error)


def interval(square, error):
    if min(square, error) < 0:
        raise ValueError("negative square")

    def floor(q):
        return math.isqrt(q.numerator * ATTO**2 // q.denominator)

    mid = floor(square)
    pad = floor(error) + 1
    low, high = max(0, mid - pad), mid + 1 + pad
    status = (
        "below"
        if high < ATTO * LIMIT
        else "exceeds"
        if low > ATTO * LIMIT
        else "unresolved"
    )
    return {
        "lower": low,
        "upper": high,
        "center_floor": mid,
        "radius_upper": pad,
        "status": status,
    }


def verify(exe, g, k, layout, values, depths, stop):
    c = path_pair(values[STEP - 2], values[STEP - 1], layout)
    base = sticking(g, k, layout, values[STEP - 1])
    data = []
    for level in depths:
        if stop.exists():
            raise InterruptedError("stopped before refinement")
        rows = moments(exe, c, level)
        result = enclose(g, base, rows, layout)
        result.update(depth=level, visits=sum(r[0] for r in rows))
        if any(
            max(r["lower"], result["lower"]) > min(r["upper"], result["upper"])
            for r in data
        ):
            raise ValueError("disjoint refinements")
        data.append(result)
    return data


def run(paths, depths, stop):
    if digest(BALANCE) != PIN or not depths or sorted(set(depths)) != list(depths):
        raise ValueError("changed prefix or unordered depth")
    g = geometry()
    k = integers(g.k)
    data = {
        "balance": PIN,
        "step": STEP,
        "units": ATTO,
        "strict_limit": int(ATTO * LIMIT),
        "depths": list(depths),
        "cases": {},
    }
    with TemporaryDirectory() as folder:
        exe, data["source"] = build(Path(folder))
        for s in HASHES:
            clock, _, u, ids, other, ix, *_ = sources(g, s)
            check_layout(g, ids, other, ix)
            if clock[STEP - 1, 0] != 1 or clock[STEP - 1, 2] != 5e-5:
                raise ValueError("wrong material stage")
            data["cases"][s] = {}
            for n, parent in zip(DEPTHS, (None, *paths), strict=True):
                if stop.exists():
                    raise InterruptedError("stop requested")
                meta = (
                    None
                    if parent is None
                    else load(HERE / f"duffy-{n}" / "comparison.json")["sides"][s]
                )
                record, values, _ = records(
                    parent, s, n, meta, ix, u, np.isnan(g.constraint)
                )
                case = load(BALANCE)["cases"][str(n)][s]
                if (
                    case["record"] != record
                    or case["windows"]["stick"]["last"] != STEP - 1
                ):
                    raise ValueError("different stick prefix")
                rows = verify(exe, g, k, (ids, other, ix), values, depths, stop)
                data["cases"][s][str(n)] = {"record": record, "rows": rows}
                print(
                    s,
                    n,
                    [(r["depth"], r["lower"], r["upper"], r["status"]) for r in rows],
                    flush=True,
                )
    return data


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("paths", nargs=3, type=Path)
    p.add_argument("--stop", required=True, type=Path)
    p.add_argument("--output", default=OUT, type=Path)
    p.add_argument("--depths", nargs="+", type=int, default=[8, 10, 12])
    p.add_argument("--check", action="store_true")
    a = p.parse_args()
    if a.output.exists() and not a.check:
        p.error("use --check to verify a saved report")
    write(run(a.paths, a.depths, a.stop), a.output, a.check)
