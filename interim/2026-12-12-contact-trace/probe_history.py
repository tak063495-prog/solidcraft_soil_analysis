"""Replay C-02 P8 and d6 at all accepted increments on 72 shared passive points."""

import argparse
import csv
import io
import math
from pathlib import Path

import numpy as np
from common_probes import REPORTS, indices, ranges
from pressure_audit import law
from pressure_report import (
    HERE,
    NAMES,
    SECOND,
    blocks,
    digest,
    geometry,
    history,
    load,
    sources,
    write,
)
from shear_replay import WIDTH, passive, trace
from traction_history import read_side

P8_FORCE = "a0d833b3ea785ce60132df95d2474f90834807b998cff15197d36314ab72d393"
OBS = "24e42107d2cdb424b4a03be82bda1738584ce57f6c83b0bd85a45e8a259eec60"
D6 = HERE / "duffy-6"
COUNT = 4156
POINTS = 72
HEADER = (
    "side",
    "increment",
    "stage",
    "stage_fraction",
    "observed",
    "slip_difference_m",
    "slip_reference_m",
    "integral_difference_m3",
    "integral_reference_m3",
    "p8_sliding",
    "d6_sliding",
    "different_states",
    "max_difference_point",
    "max_difference_m",
    "p8_active_sliding",
)


def project(jumps, shape, saved, observations, stop):
    from refined import ref

    if (
        jumps.shape != (COUNT, 25, 3)
        or shape.shape != (POINTS, 25)
        or not np.isfinite(jumps).all()
        or not np.isfinite(shape).all()
    ):
        raise ValueError("unexpected geometry")
    system = law(POINTS)
    old = np.zeros((POINTS, 3))
    tau = old.copy()
    slip = np.empty((COUNT, POINTS, 3))
    status = np.empty((COUNT, POINTS), dtype=np.uint8)
    total = old.copy()
    for i, jump in enumerate(jumps):
        if i % 64 == 0 and stop.exists():
            raise InterruptedError("stopped between material updates")
        target = shape @ jump
        parts = np.maximum(
            1, np.ceil(np.linalg.norm(target - old, axis=1) / WIDTH)
        ).astype(int)
        q, inc, st = ref.project(system, old, tau, target[:, None, :], parts)
        tau = q[:, 0]
        old = target
        total += inc[:, 0]
        slip[i] = total
        status[i] = st[:, 0]
    independent, states = passive(jumps, shape, np.ones(COUNT, dtype=bool))
    np.testing.assert_array_equal(states, status)
    np.testing.assert_array_equal(status[observations], saved["status"])
    np.testing.assert_array_equal(slip[:, :, 2], 0)
    errors = [
        float(np.max(abs(slip[:, :, :2] - independent))),
        float(np.max(abs(slip[observations] - saved["slip"]))),
    ]
    if not all(x < 1e-13 for x in errors):
        raise ValueError("slip replay differs")
    return slip[:, :, :2], status, errors


def recover(side, root, clock, fixed, original, stop):
    folder = D6 / side
    source = root / side
    record = load(folder / "record.json")
    if record != load(source / "record.json") or record["depth"] != 9:
        raise ValueError("changed d6 block list")
    rule = record["shear_quadrature"]
    receipt, saved = history(folder, side, 9, clock, rule=rule)
    approved = load(D6 / "comparison.json")["sides"][side]
    if any(approved[k] != v for k, v in receipt.items()) or rule["points"] != 294912:
        raise ValueError("wrong d6 archive")
    displacements = np.empty((COUNT, 250, 3))
    signed = np.empty((COUNT, 2))
    for span, row in blocks(
        source, side, load(SECOND / side / "audit.json"), rule=rule
    ):
        if stop.exists():
            raise InterruptedError("stopped between blocks")
        np.testing.assert_array_equal(row["u"][:, fixed], original[span][:, fixed])
        displacements[span] = row["u"].reshape(-1, 250, 3)
        signed[span] = row["signed"]
    return saved, displacements, signed


def onset(status):
    """The first sliding endpoint, distinguished from an unsampled interior switch."""
    if status.ndim != 2 or not np.isin(status, [0, 1, 2]).all() or not len(status):
        raise ValueError("invalid status")
    return [
        int(np.flatnonzero(col == 2)[0]) + 1 if (col == 2).any() else None
        for col in status.T
    ]


def count_metrics(diff, base, limit):
    num = float(np.linalg.norm(diff))
    den = float(np.linalg.norm(base))
    summary = ranges(diff, base, limit)
    return {
        "numerator": num,
        "denominator": den,
        "relative": num / den if den else None,
        "counts": summary,
    }


def metrics(delta, target, clock, anchor, limit, expected):
    error, base = (
        np.linalg.norm(a.reshape(COUNT, -1), axis=1) for a in (delta, target)
    )
    whole = count_metrics(error, base, limit)
    stages = {
        key: count_metrics(error[clock[:, 0] == k], base[clock[:, 0] == k], limit)
        for k, key in enumerate(NAMES)
    }
    for key in ("numerator", "denominator"):
        if not math.isclose(
            math.hypot(*(r[key] for r in stages.values())), whole[key], rel_tol=1e-12
        ):
            raise ValueError("stage mismatch")
    unchanged = count_metrics(error[anchor], base[anchor], limit)
    for key in ("numerator", "denominator"):
        if not math.isclose(unchanged[key], expected[key], rel_tol=1e-9, abs_tol=1e-13):
            raise ValueError("wrong observed norm")
    return error, base, {"all": whole, "observed": unchanged, "stages": stages}


def side_data(g, side, active, root, clock, p8, limit, stop):
    c, p, u, ids, other, _, _, hashes = sources(g, side)
    np.testing.assert_array_equal(c[:, :2], clock)
    anchor = indices(clock) - 1
    # The two faces assemble their coefficients separately. Check that the
    # reduced jump reproduces the full operator before replaying the archive.
    np.testing.assert_allclose(
        g.scalar_c[:, other], -g.scalar_c[:, ids], rtol=2 * np.finfo(float).eps, atol=0
    )
    np.testing.assert_allclose(
        g.scalar_c[:, ids] @ p, g.scalar_c @ u, rtol=0, atol=1e-15
    )
    meta, bulk, fields = read_side(active, side)
    if (
        meta != load(HERE / "traction-history.json")["sides"][side]["source"]
        or meta["hashes"] != hashes
    ):
        raise ValueError("wrong P8 force record")
    np.testing.assert_array_equal(bulk["clock"], c)
    p8_integral = fields["active"]["signed"]
    d6, v, d6_integral = recover(
        side,
        root,
        clock,
        ~np.isnan(g.constraint),
        u.reshape(COUNT, -1),
        stop,
    )
    d = trace(v, ids, other)
    np.testing.assert_allclose(
        g.scalar_c[:, ids] @ d, g.scalar_c @ v, rtol=0, atol=1e-15
    )
    for key in ("weight", "position", "parent"):
        np.testing.assert_array_equal(p8[key], d6[key])
    for integral, record in ((p8_integral, p8), (d6_integral, d6)):
        np.testing.assert_allclose(
            integral[anchor], record["signed_area_integral"][:, :2], rtol=0, atol=1e-13
        )
        np.testing.assert_array_equal(record["signed_area_integral"][:, 2], 0)
    a, sa, ea = project(p, g.scalar_c[:, ids], p8, anchor, stop)
    b, sb, eb = project(d, g.scalar_c[:, ids], d6, anchor, stop)
    expected = load(HERE / "common-probes.json")["depths"]["6"]["cases"][side]
    weights = np.sqrt(d6["weight"])[None, :, None]
    gap, ref, slip = metrics(
        (a - b) * weights,
        b * weights,
        clock,
        anchor,
        limit,
        expected["aggregate"]["slip"],
    )
    diff, base, area = metrics(
        p8_integral - d6_integral,
        d6_integral,
        clock,
        anchor,
        limit,
        expected["aggregate"]["own_active_signed_integral"],
    )
    local = np.linalg.norm(a - b, axis=2)
    peak = local.argmax(axis=1)
    samples = set(anchor)
    mismatches = (sa != sb).sum(axis=1)
    switches = [
        {
            "increment": int(i + 1),
            "point": int(point),
            "p8": int(sa[i, point]),
            "d6": int(sb[i, point]),
            "difference_m": float(local[i, point]),
        }
        for i, point in np.argwhere(sa != sb)
    ]
    sliding = [(state == 2).sum(axis=1) for state in (sa, sb)]
    rows = [
        [
            side,
            i + 1,
            NAMES[int(clock[i, 0])],
            float(clock[i, 1]),
            int(i in samples),
            gap[i],
            ref[i],
            diff[i],
            base[i],
            sliding[0][i],
            sliding[1][i],
            mismatches[i],
            peak[i] if local[i, peak[i]] else "",
            local[i, peak[i]],
            fields["active"]["counts"][i, 2],
        ]
        for i in range(COUNT)
    ]
    trajectories = ranges(
        np.linalg.norm(a - b, axis=(0, 2)), np.linalg.norm(b, axis=(0, 2)), limit
    )
    point_records = []
    for k, (start_a, start_b) in enumerate(zip(onset(sa), onset(sb), strict=True)):
        loc = int(local[:, k].argmax())
        point_records.append(
            {
                "point": k,
                "position": d6["position"][k].tolist(),
                "first_sliding": [start_a, start_b],
                "peak_increment": loc + 1,
                "peak_difference_m": float(local[loc, k]),
                "different_states": int(np.count_nonzero(sa[:, k] != sb[:, k])),
                "trajectory_relative": float(
                    np.linalg.norm(a[:, k] - b[:, k]) / np.linalg.norm(b[:, k])
                )
                if b[:, k].any()
                else None,
            }
        )
    return {
        "slip": slip,
        "integral": area,
        "trajectories": trajectories,
        "replay_max_m": {"p8": ea, "d6": eb},
        "different_states": int(mismatches.sum()),
        "switches": switches,
        "probes": point_records,
    }, rows


def study(active, root, stop):
    from compare_wet_joint_quadrature import LIMIT, references

    if not __debug__:
        raise ValueError("assertions required")
    if (
        digest(D6 / "comparison.json") != REPORTS[6]
        or digest(HERE / "traction-history.json") != P8_FORCE
        or digest(HERE / "common-probes.json") != OBS
    ):
        raise ValueError("changed sources")
    _, clock, archive = references()
    data = {
        "p8": P8_FORCE,
        "d6": REPORTS[6],
        "observations": OBS,
        "limit": LIMIT,
        "sides": {},
    }
    output = io.StringIO(newline="")
    table = csv.writer(output, lineterminator="\n")
    table.writerow(HEADER)
    g = geometry()
    for side, reference in archive.items():
        result, rows = side_data(g, side, active, root, clock, reference, LIMIT, stop)
        table.writerows(rows)
        data["sides"][side] = result
        print(
            side,
            result["slip"]["all"],
            result["integral"]["all"],
            result["different_states"],
            flush=True,
        )
    return data, output.getvalue().encode()


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    for key in ("active", "root", "output"):
        cli.add_argument(key, type=Path)
    cli.add_argument("--check", action="store_true")
    args = cli.parse_args()
    other = args.output.with_suffix(".csv")
    if args.output.suffix != ".json" or (
        not args.check and (other.exists() or args.output.exists())
    ):
        raise ValueError("use a new JSON and CSV pair")
    data, body = study(args.active, args.root, args.output.with_suffix(".stop"))
    if args.check:
        if other.read_bytes() != body:
            raise ValueError("changed CSV")
    else:
        with other.open("xb") as f:
            f.write(body)
    data["csv_sha256"] = digest(other)
    write(data, args.output, args.check)
