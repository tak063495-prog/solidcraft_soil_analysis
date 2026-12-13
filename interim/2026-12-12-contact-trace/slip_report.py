"""Validate the per-step integer bounds and combine the two denominator estimates."""

import argparse
import csv

from slip_history import (
    HASHES,
    HEADER,
    ROOT,
    U,
    digest,
    geometry,
    groups,
    load,
    sources,
    stats,
    write,
)

REFERENCE = ROOT / "reference-3.json"
COLUMNS = "side,step,stage,anchor,cells,units_per_metre,field_square_sum,norm_sum,reference_lower,uncertain_counts_cells"


def read_rows(path, columns):
    if path.suffix != ".json":
        raise ValueError("expected a JSON manifest")
    record = load(path)
    csv_path = path.with_suffix(".csv")
    if record["csv"] != digest(csv_path) or record["units_per_metre"] != U:
        raise ValueError("invalid step file")
    with csv_path.open(encoding="ascii", newline="") as f:
        rows = csv.reader(f)
        if next(rows) != columns.split(","):
            raise ValueError("invalid header")
        data = list(rows)
    if len(data) != 8312:
        raise ValueError("invalid step count")
    return record, data


def assemble(depth, reference, ref_rows, clocks):
    base = ROOT / f"history-{depth}.json"
    manifest, rows = read_rows(base, HEADER)
    n = 2 * 4**depth
    if (
        manifest["depth"] != depth
        or manifest["cells"] != n
        or manifest["integration_source"] != reference["integration_source"]
        or manifest["continuum_equilibrium_certified"]
        or manifest["absolute_error_upper"] is not None
    ):
        raise ValueError("incompatible history")
    summary = {
        "source": digest(base),
        "reference": digest(REFERENCE),
        "cells": n,
        "units_per_metre": U,
        "sides": {},
        "continuum_equilibrium_certified": False,
        "absolute_error_upper": None,
    }
    series = {}
    for offset, side in enumerate(HASHES):
        clock = clocks[side]
        masks = groups(clock)
        anchors = set(masks["anchors"])
        ref = reference["sides"][side]
        original = manifest["sides"][side]
        if (
            ref["record"] != original["records"]["6"]
            or original["probes"] != 448 * 72
            or any(
                original["records"][label]
                != load(ROOT / f"travel-{label}-9.json")["sides"][side]["record"]
                for label in ("p8", "6")
            )
        ):
            raise ValueError("another trajectory")
        raw = []
        tight = []
        display = []
        for i in range(4156):
            j = offset * 4156 + i
            row, den = rows[j], ref_rows[j]
            prefix = [side, str(i + 1), str(int(clock[i, 0])), str(int(i in anchors))]
            if row[:4] != prefix or den[:2] != prefix[:2]:
                raise ValueError("displaced step")
            sq, total, radius, uncertain = map(int, row[4:])
            basic, projection = map(int, den[2:])
            lower = max(basic, projection)
            if (
                radius != basic
                or min(sq, total, radius, projection, uncertain) < 0
                or uncertain > n
                or total * total > n * sq
                or total * total < sq
                or (i < 829 and any((sq, lower, uncertain)))
            ):
                raise ValueError("invalid bounds")
            raw.append((sq, total, radius, uncertain))
            tight.append((sq, total, lower, uncertain))
            display.append(",".join([*prefix, *map(str, (n, U, *tight[-1]))]))
        if (
            ref["positive"] != sum(x[2] > 0 for x in tight)
            or ref["improved"]
            != sum(a[2] < b[2] for a, b in zip(raw, tight, strict=True))
            or original["groups"] != {k: stats(raw, m, n) for k, m in masks.items()}
        ):
            raise ValueError("inconsistent totals")
        summary["sides"][side] = {k: stats(tight, m, n) for k, m in masks.items()}
        series[side] = display
    return summary, series


def archive(depths):
    reference, ref_rows = read_rows(
        REFERENCE, "side,step,radius_lower,projection_lower"
    )
    if reference["cells"] != 128:
        raise ValueError("different elastic enclosure")
    g = geometry()
    clocks = {side: sources(g, side)[0] for side in HASHES}
    return {
        str(depth): assemble(depth, reference, ref_rows, clocks) for depth in depths
    }


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--depth", type=int, nargs="+", default=[6, 7, 8])
    cli.add_argument("--check", action="store_true")
    args = cli.parse_args()
    for d, (result, _) in archive(args.depth).items():
        write(result, ROOT / f"bounded-{d}.json", args.check)
        for s, rows in result["sides"].items():
            print(d, s, *[r["relative_upper_ppb"] for r in rows.values()])
