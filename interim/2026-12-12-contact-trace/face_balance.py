"""Check 600 free equations and enclose the elastic equilibrium on proved P4 branches."""

import argparse
import hashlib
import math
from itertools import pairwise
from pathlib import Path

import numpy as np
from contact_travel import (
    HASHES,
    HERE,
    accepted,
    check_layout,
    coefficients,
    digest,
    geometry,
    sources,
    write,
)
from face_equilibrium import DEFECT, INVERSE, LIMIT, UNIT, operator, residuals, robust
from pressure_report import NAMES, TOL, arrays, load, report
from stick_prefix import cone

OUT = HERE / "contact-travel" / "face-balance.json"
DEPTHS = ("p8", 4, 5, 6)
WINDOWS = {"stick": (1, 829), "open_1": (1050, 2002), "open_2": (3614, 3705)}


def records(parent, side, depth, meta, ix, u, free):
    travel = load(HERE / "contact-travel" / f"travel-{depth}-9.json")["sides"][side]
    prefix = load(HERE / "contact-travel" / "stick-prefix.json")[side][str(depth)]
    source = (
        HERE / "traction-history.json"
        if depth == "p8"
        else parent / side / "record.json"
    )
    record = digest(source)
    if (
        record != prefix["record"]
        or record != travel["record"]
        or prefix["proved_zero"] != WINDOWS["stick"][1]
        or travel["fully_open"] != 1045
        or [(r["first"], r["last"]) for r in travel["windows"]]
        != list(WINDOWS.values())[1:]
    ):
        raise ValueError("changed trajectory or windows")
    ref = u.reshape(4156, 750)
    if depth == "p8":
        return record, ref, None
    folder = HERE / f"duffy-{depth}" / side
    if load(source) != load(folder / "record.json"):
        raise ValueError("different audited solution")
    history = accepted(parent, side, ix, depth)
    np.testing.assert_array_equal(
        history["steps"], arrays(folder / "steps.npz", meta["steps_sha256"])["steps"]
    )
    np.testing.assert_array_equal(history["u"][:, ~free], ref[:, ~free])
    checks = arrays(folder / "replay.npz", meta["audit"]["replay"])["checks"]
    return record, history["u"], checks[:, 1]


def summarize(rows):
    if not rows or any(j[0] != i[0] + 1 for i, j in pairwise(rows)):
        raise ValueError("missing or unordered step")
    worst = max(rows, key=lambda r: r[1])
    largest = max(rows, key=lambda r: r[2])
    return {
        "first": rows[0][0],
        "last": rows[-1][0],
        "tested": len(rows),
        "below": sum(r[1] < LIMIT**2 for r in rows),
        "peak_step": worst[0],
        "peak_squared": [worst[1].numerator, worst[1].denominator],
        "peak_ratio": math.sqrt(worst[1]),
        "enclosed": sum(r[3] for r in rows),
        "largest_linear_radius_step": largest[0],
        "largest_linear_radius_1e-18_m": largest[2],
        "max_delta_to_replay": None if rows[0][4] is None else max(r[4] for r in rows),
    }


def verify(g, ops, layout, clock, v, replay, stop):
    output = {}
    trace = hashlib.sha256()
    for name, (first, last) in WINDOWS.items():
        stick = name == "stick"
        cumulative = True
        rows = []
        for start in range(first - 1, last, 96):
            if stop.exists():
                raise InterruptedError("stopped before next block")
            block = slice(start, min(start + 96, last))
            results = residuals(g, ops[stick], v[block], clock[block])
            for i, (square, radius) in enumerate(results, start):
                p, den, kind = coefficients(v[i], *layout)
                if (stick and cone(p)[0] != "inside") or (not stick and kind != "open"):
                    raise ValueError(f"unproved saved branch at {i + 1}")
                safe = robust(p, den, radius, stick)
                # Sticking requires a connected prefix of corrected endpoints.
                # On a fully open face all tractions vanish for any prior slip.
                cumulative = safe and (not stick or cumulative)
                diff = (
                    None
                    if replay is None
                    else abs(math.sqrt(square) - float(replay[i]))
                )
                rows.append((i + 1, square, radius, cumulative, diff))
                trace.update(f"{i + 1} {square} {radius} {int(cumulative)}\n".encode())
        if rows[0][0] != first or rows[-1][0] != last:
            raise ValueError("incomplete endpoint coverage")
        result = summarize(rows)
        stages = clock[first - 1 : last, 0]
        result["stages"] = {
            NAMES[int(j)]: summarize(
                [r for r, k in zip(rows, stages, strict=True) if j == k]
            )
            for j in np.unique(stages)
        }
        output[name] = result
    return {"trace_sha256": trace.hexdigest(), "windows": output}


def run(paths, stop):
    g = geometry()
    if TOL != float(LIMIT):
        raise ValueError("different tolerance")
    data = {
        "tolerance": str(LIMIT),
        "radius_unit_m": f"1/{UNIT}",
        "inverse_bound": str(INVERSE),
        "defect_bound": str(DEFECT),
        "cases": {},
    }
    layouts = {s: sources(g, s) for s in HASHES}
    layout = layouts["plus"][3:6]
    for _, _, _, ids, other, ix, *_ in layouts.values():
        check_layout(g, ids, other, ix)
        for a, b in zip(layout, (ids, other, ix), strict=True):
            np.testing.assert_array_equal(a, b)
    if stop.exists():
        raise InterruptedError("stop requested")
    ops = {flag: operator(g, *layout, flag) for flag in (True, False)}
    for depth, parent in zip(DEPTHS, (None, *paths), strict=True):
        meta = {s: None for s in HASHES}
        if depth != "p8":
            folder = HERE / f"duffy-{depth}"
            archive = report(folder, 9, shear_depth=depth)
            if archive != load(folder / "comparison.json"):
                raise ValueError("different archived audit")
            meta = archive["sides"]
        cases = {}
        for s in HASHES:
            clock, _, u = layouts[s][:3]
            record, v, replay = records(
                parent, s, depth, meta[s], layout[2], u, np.isnan(g.constraint)
            )
            case = verify(g, ops, layout, clock, v, replay, stop)
            case["record"] = record
            cases[s] = case
            print(
                depth,
                s,
                [
                    (
                        r["below"],
                        r["enclosed"],
                        r["peak_ratio"],
                        r["largest_linear_radius_1e-18_m"],
                    )
                    for r in case["windows"].values()
                ],
                flush=True,
            )
        data["cases"][str(depth)] = cases
    return data


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("paths", type=Path, nargs=3)
    parser.add_argument("--stop", type=Path, required=True)
    parser.add_argument("--check", action="store_true")
    args = parser.parse_args()
    if OUT.exists() and not args.check:
        parser.error("use --check to reverify the existing report")
    result = run(args.paths, args.stop)
    write(result, OUT, args.check)
