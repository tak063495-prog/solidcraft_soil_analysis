"""Render the previous and tightened per-step bounds from audited integer histories."""

import argparse
import json
from fractions import Fraction

from slip_combined import OUT, ROOT, N, archive, ceil_sqrt, history, load

PAGE = ROOT / "shear.html"
TEMPLATE = ROOT.parent / "slip-onset.template.html"
NAMES = ("field", "signed")
THRESHOLD = 1000000


def relative(square, bottom):
    if not bottom:
        return None
    value = ceil_sqrt(Fraction(square * 10**18, bottom))
    if value > 2**53 - 1 or (value <= THRESHOLD) != (square * 10**6 <= bottom):
        raise ValueError("unsafe displayed bound")
    return value


def entry(sq, total, field, signed):
    return [relative(sq, N * field**2), relative(total**2, N * N * signed**2)]


def series():
    report, table = history()
    if report != load(OUT):
        raise ValueError("combined audit changed")
    _, before = archive([8])["8"]
    result = {}
    for side, rows in table.items():
        cells = []
        for line, row in zip(before[side], rows, strict=True):
            parts = line.split(",")
            sq, total, ref = map(int, parts[6:9])
            cells.append(
                [
                    int(parts[2]),
                    int(parts[3]),
                    *entry(sq, total, ref, ref),
                    *entry(*row),
                ]
            )
        for j, kind in enumerate(NAMES):
            changes = [
                i
                for i, x in enumerate(cells, 1)
                if (x[2 + j] is None or x[2 + j] > THRESHOLD)
                and x[4 + j] is not None
                and x[4 + j] <= THRESHOLD
            ]
            if (
                not changes
                or not 830 <= changes[0] <= changes[-1] <= 1024
                or changes != list(range(changes[0], changes[-1] + 1))
            ):
                raise ValueError("expected one contiguous gain in shear")
            for offset, key in ((2, "previous"), (4, "combined")):
                count = sum(
                    x[offset + j] is not None and x[offset + j] <= THRESHOLD
                    for x in cells
                )
                if count != report["sides"][side]["all"][key][kind + "_bounded"]:
                    raise ValueError("different decision count")
            for x in cells:
                if x[2 + j] is not None and (x[4 + j] is None or x[4 + j] > x[2 + j]):
                    raise ValueError("weaker bound")
        result[side] = cells
    return result


def render():
    text = TEMPLATE.read_text(encoding="utf8")
    if text.count("@@ROWS@@") != 1:
        raise ValueError("wrong template")
    raw = json.dumps(series(), separators=(",", ":"), allow_nan=False)
    return text.replace("@@ROWS@@", raw).encode()


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--check", action="store_true")
    args = cli.parse_args()
    body = render()
    if args.check:
        if PAGE.read_bytes() != body:
            raise ValueError("different slip comparison")
    else:
        with PAGE.open("xb") as f:
            f.write(body)
