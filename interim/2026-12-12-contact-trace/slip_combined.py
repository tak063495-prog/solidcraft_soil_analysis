"""Intersect certified bounds, keeping field and signed denominators distinct."""

import argparse
import csv
from fractions import Fraction

from slip_disk import HASHES, PREFIX, ROOT, U, V, digest, load, write
from slip_disk import HEADER as DISK_HEADER
from slip_history import ceil_sqrt
from slip_report import archive, read_rows
from slip_shear import END
from slip_shear import HEADER as SHEAR_HEADER

DISK = ROOT / "disk-6.json"
SHEAR = ROOT / "shear-6.json"
BASE = ROOT / "bounded-8.json"
OUT = ROOT / "combined.json"
N = 2 * 4**8
M = 2 * 4**6


def aggregate(rows):
    """Rows contain field square sum, signed sum bound, and separate norm floors."""

    def ratio(p, q):
        return ceil_sqrt(Fraction(p * 10**18, q)) if q else None

    sq = sum(a for a, _, _, _ in rows)
    signed = sum(b * b for _, b, _, _ in rows)
    field_ref = N * sum(c * c for _, _, c, _ in rows)
    signed_ref = N * N * sum(d * d for _, _, _, d in rows)
    return {
        "steps": len(rows),
        "field_upper_ppb": ratio(sq, field_ref),
        "signed_upper_ppb": ratio(signed, signed_ref),
        "field_pass": sq * 10**6 <= field_ref if field_ref else None,
        "signed_pass": signed * 10**6 <= signed_ref if signed_ref else None,
        "field_positive": sum(c > 0 for _, _, c, _ in rows),
        "signed_positive": sum(d > 0 for _, _, _, d in rows),
        "field_bounded": sum(c > 0 and a * 10**6 <= N * c * c for a, _, c, _ in rows),
        "signed_bounded": sum(
            d > 0 and b * b * 10**6 <= N * N * d * d for _, b, _, d in rows
        ),
    }


def combine(series, bounds, shear):
    trial = []
    old = []
    stages = []
    anchors = []
    for i, (line, row) in enumerate(zip(series, bounds, strict=True), 1):
        fields = line.split(",")
        if (
            fields[:2] != row[:2]
            or int(row[1]) != i
            or list(map(int, fields[4:6])) != [N, U]
        ):
            raise ValueError("misaligned slip row")
        stage, anchor = map(int, fields[2:4])
        stages.append(stage)
        if anchor:
            anchors.append(i - 1)
        sq, total, ref = map(int, fields[6:9])
        field, signed = map(int, row[2:])
        if min(field, signed) < 0 or (i <= PREFIX and (field or signed)):
            raise ValueError("invalid disk bound")
        old.append((sq, total, ref, ref))
        if PREFIX < i <= END:
            data = shear[i - PREFIX - 1]
            if data[:2] != fields[:2] or stage != 1:
                raise ValueError("misaligned shear row")
            a, b, stick = map(int, data[2:])
            if not 0 <= stick <= M or min(a, b) < 0 or not a <= b * b <= M * a:
                raise ValueError("invalid shear bound")
            # Both rules cover the same unit square; rescale before comparing.
            sq = min(sq, a * (N // M))
            total = min(total, b * (N // M))
        # On unit area the signed norm is a lower bound for the spatial norm.
        trial.append((sq, total, max(field, signed, ref), max(signed, ref)))
    if len(series) != 4156 or len(shear) != END - PREFIX or len(anchors) != 448:
        raise ValueError("incomplete grid")
    masks = {"all": range(4156), "anchors": anchors}
    masks.update(
        {f"stage_{k}": [j for j, s in enumerate(stages) if s == k] for k in range(7)}
    )
    reports = {}
    for key, ids in masks.items():
        initial, current = (
            aggregate([table[i] for i in ids]) for table in (old, trial)
        )
        reports[key] = {"previous": initial, "combined": current}
    return reports, trial


def history():
    previous, series = archive([8])["8"]
    if previous != load(BASE):
        raise ValueError("different base bounds")
    disk, rows = read_rows(DISK, DISK_HEADER)
    shear = load(SHEAR)
    file = SHEAR.with_suffix(".csv")
    if (
        disk["cells"] != M
        or disk["projection_units_per_metre"] != V
        or shear["units_per_metre"] != U
        or shear["cells"] != M
        or shear["csv"] != digest(file)
    ):
        raise ValueError("different disk or shear rule")
    with file.open(encoding="ascii", newline="") as f:
        reader = csv.reader(f)
        if next(reader) != SHEAR_HEADER.split(","):
            raise ValueError("shear columns")
        early = list(reader)
    length = END - PREFIX
    if len(early) != 2 * length:
        raise ValueError("incomplete shear path")
    summary = {
        "sources": {x.name: digest(x) for x in [BASE, DISK, SHEAR]},
        "sides": {},
        "absolute_error_upper": None,
        "continuum_equilibrium_certified": False,
    }
    tables = {}
    for j, side in enumerate(HASHES):
        path = load(ROOT / "history-8.json")["sides"][side]["records"]
        if (
            disk["sides"][side]["record"] != path["6"]
            or shear["sides"][side]["records"] != path
            or disk["sides"][side]["probes"] != 448 * 72
            or shear["sides"][side]["probes"] != 128 * 72
        ):
            raise ValueError("different saved trajectories")
        block = rows[j * 4156 : (j + 1) * 4156]
        for k, key in enumerate(("positive_field", "positive_signed"), 2):
            if sum(int(r[k]) > 0 for r in block) != disk["sides"][side][key]:
                raise ValueError("different positivity count")
        report, values = combine(
            series[side], block, early[j * length : (j + 1) * length]
        )
        summary["sides"][side] = report
        tables[side] = values
    return summary, tables


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--check", action="store_true")
    args = cli.parse_args()
    out, _ = history()
    write(out, OUT, args.check)
    for side, v in out["sides"].items():
        print(side, v["all"], v["stage_1"]["combined"])
