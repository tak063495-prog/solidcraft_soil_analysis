"""Enclose accumulated signed slip at full opening from contact duration alone."""

import argparse
import hashlib
import math
import subprocess
from fractions import Fraction
from pathlib import Path
from tempfile import TemporaryDirectory

import numpy as np
from duffy_pair import accepted
from normal_paths import sources
from normal_rational import basis, classify, dyadic
from pressure_exact import check_layout
from pressure_report import HASHES, HERE, digest, geometry, load, write
from traction_history import read_side

UNIT = 1 << 60
REFINEMENT = 9


def build(folder):
    base = (HERE / "normal_partial.rs").read_bytes().split(b"fn full(")[0]
    source = base + (HERE / "contact_travel.rs.inc").read_bytes()
    path = folder / "travel.rs"
    exe = (folder / "travel.exe").resolve()
    with path.open("xb") as f:
        f.write(source)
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
    return exe, hashlib.sha256(source).hexdigest()


def intervals(exe, requests, depth):
    if not 0 <= depth <= 12 or any(
        a.shape != (4, 15)
        or a.dtype != object
        or any(type(v) is not int or abs(v) > UNIT for v in a.flat)
        for a in requests
    ):
        raise ValueError("invalid travel request")
    if not requests:
        return []
    text = "".join(
        str(depth) + " " + " ".join(map(str, a.flat)) + "\n" for a in requests
    )
    proc = subprocess.run([exe], input=text.encode(), capture_output=True, check=True)
    result = []
    for line in proc.stdout.splitlines():
        x0, x1, y0, y1, n = map(int, line.split())
        if n < 1 or x1 < x0 or y1 < y0:
            raise ValueError("invalid bounds")
        result.append((np.array([[x0, x1], [y0, y1]], dtype=object), n))
    if proc.stderr or len(result) != len(requests):
        raise ValueError("incomplete results")
    return result


def coefficients(v, ids, other, ix):
    """Keep a single rational denominator before any subtraction or rotation."""
    a = v.reshape(-1, 3)
    numer, den = dyadic(np.r_[a[ids].ravel(), a[other].ravel()])
    first, second = numer.reshape(2, 25, 3)
    root, m = basis()[0]
    jump = first - second
    # Positive normal coordinate means compression.
    jump[:, 2] *= -1
    p = jump[ix].transpose(0, 2, 1) @ root.T
    state = classify(p[:, 2])[0]
    if state == "open" and any(not face.any() for face in p[:, 2]):
        # A zero face may be in closed contact through the whole interval.
        state = "mixed"
    return p, den * m, state


def step(old, new):
    """Return bounds on the integral or two quartic face requests."""
    p, d, a = old
    q, e, b = new
    delta = q[:, :2] * d - p[:, :2] * e
    if a in ("compression", "zero") and b in ("compression", "zero"):
        # Each Bernstein coefficient integrates to 1/30 on either face.
        values = delta.sum(axis=(0, 2)) * UNIT
        factor = 30 * d * e
        return np.column_stack((values // factor, -((-values) // factor))), None
    if a == b == "open":
        return np.zeros((2, 2), dtype=object), None
    poly = np.concatenate([p[:, 2:3] * e, q[:, 2:3] * d, delta], axis=1)
    return None, (poly * UNIT) // (d * e)


def integrate(exe, depth, paths, stop):
    zero = np.zeros((2, 3, 15), dtype=object)
    old = (zero, 1, "zero")
    opened = []
    todo = []
    rows = []
    for i, new in enumerate(paths):
        if i % 128 == 0 and stop.exists():
            raise InterruptedError("stop requested before next displacement block")
        opened.append(new[2] == "open")
        value, request = step(old, new)
        rows.append(value)
        if request is not None:
            todo.append((i, request))
        old = new
    visits = 0
    for start in range(0, len(todo), 8):
        if stop.exists():
            raise InterruptedError("stop requested before next integration block")
        block = todo[start : start + 8]
        result = intervals(exe, [face for _, req in block for face in req], depth)
        for j, (i, _) in enumerate(block):
            (left, n), (right, m) = result[2 * j : 2 * j + 2]
            visits += n + m
            # Each face is half a square metre. Each returned box bounds a mean.
            total = left + right
            rows[i] = np.column_stack((total[:, 0] // 2, -((-total[:, 1]) // 2)))
    return (
        np.cumsum(np.stack(rows), axis=0),
        np.array(opened),
        [i + 1 for i, _ in todo],
        visits,
    )


def ceil_sqrt(q):
    root = math.isqrt(q.numerator // q.denominator)
    return root + int(root**2 < q)


def bound(box, value):
    """Use exact squared distances to a rectangle. Store ratios in parts per billion."""
    if box.shape != (2, 2) or not np.isfinite(value).all():
        raise ValueError("invalid rectangle or reference")
    distance = Fraction(0)
    denominator = 0
    for (lo, hi), x in zip(box, value, strict=True):
        if lo > hi:
            raise ValueError("inverted bounds")
        v = Fraction(float(x)) * UNIT
        distance += max(abs(lo - v), abs(hi - v)) ** 2
        denominator += max(0, lo, -hi) ** 2
    return {
        "distance_upper_1e-15_m3": ceil_sqrt(distance * 10**30 / (UNIT * UNIT)),
        "relative_upper_ppb": ceil_sqrt(distance * 10**18 / denominator)
        if denominator
        else None,
        "within_one_per_mille": distance * 10**6 <= denominator
        if denominator
        else None,
    }


def windows(sums, opened, signed):
    if len(sums) != len(opened) or len(signed) != len(opened):
        raise ValueError("different numbers of observations")
    results = []
    for start, end in np.flatnonzero(np.diff(np.r_[False, opened, False])).reshape(
        -1, 2
    ):
        if not np.all(sums[start:end] == sums[start]):
            raise ValueError("continuous slip changed while fully separated")
        values = signed[start:end]
        # Do not extrapolate from the first step: verify every saved value.
        if not np.all(values == values[0]):
            raise ValueError("signed slip changed while fully separated")
        results.append(
            {
                "first": int(start + 1),
                "last": int(end),
                "sampled_m3": values[0].tolist(),
                "continuous_box": sums[start].tolist(),
                **bound(sums[start], values[0]),
            }
        )
    return results


def evaluate(exe, solved, side, level, depth, stop):
    g = geometry()
    clock, _, u, ids, other, ix, *_ = sources(g, side)
    check_layout(g, ids, other, ix)
    if level == "p8":
        source = HERE / "traction-history.json"
        record = digest(source)
        meta, bulk, forces = read_side(solved, side)
        if meta != load(source)["sides"][side]["source"]:
            raise ValueError("different P8 replay")
        np.testing.assert_array_equal(clock, bulk["clock"])
        history = {"u": u, "signed": forces["active"]["signed"]}
    else:
        source = solved / side / "record.json"
        record = digest(source)
        history = accepted(solved, side, ix, level)
    paths = (coefficients(v, ids, other, ix) for v in history["u"])
    sums, opened, steps, visits = integrate(exe, depth, paths, stop)
    if record != digest(source) or len(sums) != len(clock):
        raise ValueError("changed solution")
    spans = windows(sums, opened, history["signed"])
    stats = {
        "record": record,
        "steps": len(sums),
        "integrated_transitions": len(steps),
        "visits": visits,
        "fully_open": int(opened.sum()),
        "anchors": int(np.count_nonzero(opened & ((clock[:, 1] * 64) % 1 == 0))),
        "windows": spans,
    }
    print(
        side,
        level,
        stats["fully_open"],
        [r["relative_upper_ppb"] for r in spans],
        flush=True,
    )
    if level == "p8":
        stats["comparisons"] = {
            name: windows(sums, opened, row["signed"]) for name, row in forces.items()
        }
    return stats


def run(solved, work, out, level, depth, check):
    if not __debug__:
        raise ValueError("assertions required")
    work.mkdir(parents=True, exist_ok=True)
    stop = work / "stop"
    if stop.exists():
        raise InterruptedError("stopped before build")
    with TemporaryDirectory(dir=work) as tmp:
        exe, source = build(Path(tmp))
        cases = {
            side: evaluate(exe, solved, side, level, depth, stop) for side in HASHES
        }
    if not check:
        out.mkdir(parents=True, exist_ok=True)
    write(
        {
            "shear_depth": level,
            "depth": depth,
            "source": source,
            "units_per_metre": UNIT,
            "sides": cases,
            "full_history_relative_upper": None,
        },
        out / f"travel-{level}-{depth}.json",
        check,
    )


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    for key in ("solved", "work", "out"):
        cli.add_argument(key, type=Path)
    cli.add_argument(
        "level", type=lambda x: x if x == "p8" else int(x), choices=("p8", 4, 5, 6)
    )
    cli.add_argument("--depth", type=int, default=REFINEMENT, choices=range(13))
    cli.add_argument("--check", action="store_true")
    run(**vars(cli.parse_args()))
