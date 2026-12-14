"""Separate distance and work per unit slip in the C-01 recontact discrepancy."""

import argparse
import json
import math
from fractions import Fraction
from pathlib import Path

import numpy as np
from assess import metric
from boundary_reaction import dyadic
from opening_pair import native
from route_report import replay
from work_origins import (
    FIELD,
    GRID,
    HERE,
    LEVELS,
    PAIRS,
    POINTS,
    SOURCES,
    STAGES,
    allocate,
    paired_study,
    read,
    require,
    sha,
)

NATIVE = {
    "opening-pair-75.json": "b2591e91320e49be69025def401be9f23c9f817f3d4c9c74643059f911984807",
    "opening-75.json": "3b5333f971912d62407d5523240564587e4ca822c7d6cc91de6ca0326f3779e6",
}
REFERENCE = "772a979a78a4fb34da9e223a9fc5204e95be27f6d23637ba0b3b72d5a2e7bc84"
KEYS = ("distance", "work_per_slip", "unpaired")
WINDOW = slice(3 * GRID - 1, 4 * GRID)


def parts(w0, w1, l0, l1):
    """Exact symmetric product difference. Never divide by a missing length."""
    require(min(w0, w1, l0, l1) >= 0, "negative increment")
    if l0 == 0 or l1 == 0:
        return (0, 0, w1 - w0)
    # Units cancel between the work/length factor and distance. Work and
    # accumulated slip may have different dyadic denominators.
    common = 2 * l0 * l1
    distance = Fraction((l1 - l0) * (w1 * l0 + w0 * l1), common)
    resistance = Fraction((l1 + l0) * (w1 * l0 - w0 * l1), common)
    require(distance + resistance == w1 - w0, "unbalanced split")
    return (distance, resistance, 0)


def packed(parts, scale):
    return [float(Fraction(p, scale)) for p in parts]


def exact_sum(terms):
    """Pair similar-sized denominators before merging long rational histories."""
    values = list(terms)
    while len(values) > 1:
        values = [
            values[i] + values[i + 1] if i + 1 < len(values) else values[i]
            for i in range(0, len(values), 2)
        ]
    return values[0] if values else 0


def breakdown(work, unit, length, *, skip=0):
    """Keep signs across adjacent levels, then sum over all points and intervals."""
    require(
        work.shape == length.shape
        and length.dtype == object
        and np.array_equal(length[0, :, 0], length[1, :, 0])
        and (length >= 0).all()
        and (np.diff(length, axis=2) >= 0).all(),
        "invalid slip history",
    )
    reference, _ = allocate(work, unit, skip=skip)
    delta = work[:, 0, 1:] - work[:, 1, 1:]
    # An earlier work increment can change every later observation.
    delta[:, :skip] = 0
    tail = delta.sum(axis=0)[::-1].cumsum(axis=0)[::-1]
    dw = np.diff(work, axis=2)
    dl = np.diff(length, axis=2)
    count, points = tail.shape
    # Only the recontact range in which a route differs needs rational arithmetic.
    scale = unit**2
    rows = []
    point_terms = [[0, 0, 0] for _ in range(points)]
    for k, sign in enumerate((1, -1)):
        subtotal = 0
        for j in range(count):
            term = [0, 0, 0]
            one_sided = 0
            active = 0
            for i in range(points):
                a, b = dw[:, k, j, i]
                c, d = dl[:, k, j, i]
                if a == b and c == d:
                    continue
                active += 1
                one_sided += int(c == 0 or d == 0)
                for t, value in enumerate(parts(a, b, c, d)):
                    contribution = sign * tail[j, i] * value
                    term[t] += contribution
                    point_terms[i][t] += contribution
            if active:
                rows.append(
                    {
                        "end": j + 1,
                        "side": k,
                        "changed": active,
                        "unpaired": one_sided,
                        "terms": packed(term, scale),
                    }
                )
                subtotal += sum(term)
        require(subtotal == int(reference["numerators"]["levels"][k]), "level split")
    overall = [exact_sum(column) for column in zip(*point_terms, strict=True)]
    require(
        sum(overall) == int(reference["numerators"]["total"]),
        "unbalanced full-grid split",
    )
    expected = (delta[1] ** 2 - delta[0] ** 2).sum(axis=0)
    require(
        all(
            sum(row) == target
            for row, target in zip(point_terms, expected, strict=True)
        ),
        "point split",
    )
    return {
        "before_norm": reference["before"],
        "after_norm": reference["after"],
        "squared_change": reference["squared_change"],
        "terms": packed(overall, scale),
        "points": [packed(row, scale) for row in point_terms],
        "intervals": rows,
    }


def fetch(parent, weighted, base75, slip75, route):
    if route == "opening-75":
        records = []
        for file, digest in NATIVE.items():
            path = HERE / file
            require(sha(path) == digest, "changed native report")
            records.append(read(path))
        require(
            records[0]["weighted_sha256"] == NATIVE["opening-75.json"],
            "wrong native comparison",
        )
        reports = [records[0]["control"], records[1]]
        streams = []
        for index, folder in enumerate((base75, slip75)):
            group = []
            for n in LEVELS:
                evidence, h = native(folder / str(n), n, index == 0)
                item = reports[index]["levels"][str(n)]
                require(
                    evidence
                    == {k: v for k, v in item.items() if k != "matching_prefix"},
                    "changed native level",
                )
                group.append(h)
            streams.append(group)
    else:
        path = HERE / (
            "weighted-step.json"
            if route == "original"
            else f"weighted-{route}-report.json"
        )
        require(sha(path) == SOURCES[route], "changed route report")
        trial = read(path)
        key, baseline, controls, targets = paired_study(parent, weighted, trial)
        require(
            key == route and trial["build"]["proposal"] == "slip-weight-4",
            "wrong comparison",
        )
        reports = [baseline, trial]
        streams = [
            [
                replay(path, report["levels"][str(n)])
                for n, path in zip(LEVELS, group, strict=True)
            ]
            for group, report in zip((controls, targets), reports, strict=True)
        ]
    for name in (FIELD, "accumulated"):
        for group, report in zip(streams, reports, strict=True):
            series = [h.grid(name, GRID) for h in group]
            require(
                metric(name, *series) == report["fields"][name]["common"],
                "changed full metric",
            )
            require(
                dict(
                    points=GRID,
                    **metric(name, *(v[3 * GRID : 4 * GRID] for v in series)),
                )
                == report["fields"][name]["by_stage"]["recontact"],
                "changed recontact metric",
            )
    return streams


def route_data(streams):
    def grid(name):
        return np.stack(
            [[h.grid(name, GRID)[WINDOW] for h in group] for group in streams]
        )

    gaps = grid("gap")
    require(
        gaps.shape == (2, 3, GRID + 1, POINTS) and np.isfinite(gaps).all(),
        "invalid gaps",
    )
    closed = (gaps <= 0).all(axis=-1)
    first = int(closed[0, 0].argmax())
    require(
        first > 0
        and closed.any(axis=-1).all()
        and (closed.argmax(axis=-1) == first).all(),
        "different first closure",
    )
    work, length = grid(FIELD), grid("accumulated")
    for data in (work, length):
        require(
            data.shape == gaps.shape
            and np.array_equal(data[0, :, :first], data[1, :, :first]),
            "changed before closure",
        )
    w, unit = dyadic(work)
    l, _ = dyadic(length)
    pairs = {}
    for j, pair in enumerate(PAIRS):
        pairs[pair] = breakdown(w[:, j : j + 2], unit, l[:, j : j + 2])
    return {"first_closed": first, "pairs": pairs}


def study(parent, weighted, base75, slip75):
    previous = HERE / "work-origins.json"
    require(
        sha(previous) == REFERENCE and STAGES[3] == "recontact", "wrong prior study"
    )
    prior = read(previous)["routes"]
    data = {
        "grid": GRID,
        "levels": list(LEVELS),
        "components": list(KEYS),
        "units": "(kPa m)^2",
        "reference": REFERENCE,
        "native": NATIVE,
        "routes": {},
    }
    for route in (*SOURCES, "opening-75"):
        streams = fetch(parent, weighted, base75, slip75, route)
        result = route_data(streams)
        if route != "opening-75":
            expected = prior[route]["result"]
            require(result["first_closed"] == expected["full_grid"], "wrong closure")
            for name, item in result["pairs"].items():
                original = expected["pairs"][name]["density"]
                require(
                    item["squared_change"] == original["squared_change"]
                    and all(
                        math.isclose(math.fsum(row), v, rel_tol=1e-11, abs_tol=1e-30)
                        for row, v in zip(
                            item["points"], original["point_terms"], strict=True
                        )
                    ),
                    "wrong origin comparison",
                )
        if route == "alternate":
            require(result == data["routes"]["original"], "shared path differs")
        data["routes"][route] = result
    return data


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    for name in ("parent", "weighted", "base75", "slip75", "output"):
        cli.add_argument(name, type=Path)
    cli.add_argument("--check", action="store_true")
    a = cli.parse_args()
    data = study(a.parent, a.weighted, a.base75, a.slip75)
    raw = (json.dumps(data, indent=2, allow_nan=False) + "\n").encode()
    if a.check:
        require(a.output.read_bytes() == raw, "changed breakdown")
    else:
        with a.output.open("xb") as f:
            f.write(raw)
    for route, record in data["routes"].items():
        for pair, v in record["pairs"].items():
            print(
                route,
                record["first_closed"],
                pair,
                *(round(x * 1e12, 5) for x in [v["squared_change"], *v["terms"]]),
            )
