"""Make a self-contained comparison of the C-01 matched floor and reference."""

import argparse
import json
import math
from pathlib import Path

import numpy as np
from matched_terms import GRID, HERE, LEVELS, STAGES, WORK, read, require, sha, verify

NAMES = {
    "reaction": ("反力", "kN"),
    "u": ("変位", "m"),
    "strain": ("ひずみ", "1"),
    "stress": ("応力", "kPa"),
    "void": ("間隙比", "1"),
    "jump": ("相対変位", "m"),
    "endpoint_work": ("終点仕事", "kPa m"),
    WORK: ("累積塑性散逸", "kPa m"),
}
STAGE = {"open": "開離", "recontact": "再接触"}


def contact(folder, record):
    path = folder / "fields" / "contact_status.bin"
    row = record["fields"]["fields"]["contact_status"]
    require(
        row["shape"] == [32] and row["dtype"] == "|u1" and sha(path) == row["sha256"],
        "different point status",
    )
    data = np.fromfile(path, dtype=np.uint8).reshape(len(STAGES), GRID, 32)
    require(np.all(data <= 2), "invalid status")
    return data


def load_counts(baseline, matched):
    series = []
    for root, source in (
        (baseline, read(HERE / "opening-75.json")),
        (matched, read(HERE / "matched.json")["matched"]),
    ):
        for n in LEVELS:
            series.append(contact(root / str(n), source["levels"][str(n)]))
    require(
        all(np.array_equal(row, series[0]) for row in series),
        "different contact stages",
    )
    return {
        key: (series[0][STAGES.index(key)] == 0).sum(axis=1).tolist() for key in STAGE
    }


def checked_data(counts):
    terms = read(HERE / "matched-terms.json")
    report = read(HERE / "matched.json")
    a, b = read(HERE / "opening-75.json"), report["matched"]
    require(
        terms["matched"] == sha(HERE / "matched.json")
        and terms["reference"] == report["reference"] == sha(HERE / "opening-75.json")
        and tuple(terms["levels"]) == tuple(LEVELS),
        "changed inputs",
    )
    require(
        set(counts) == set(STAGE)
        and all(
            len(row) == GRID and all(type(x) is int and 0 <= x <= 32 for x in row)
            for row in counts.values()
        ),
        "incomplete point counts",
    )
    expected = {
        (name, key)
        for name, stages in b["verdict"]["exceptions"].items()
        for key in stages
    }
    expected.update((WORK, key) for key in STAGE)
    out = []
    for row in terms["rows"]:
        field, stage = row["field"], row["stage"]
        require((field, stage) in expected, "unexpected metric")
        expected.remove((field, stage))
        metrics = [r["fields"][field]["by_stage"][stage] for r in (a, b)]
        require(row["metrics"] == metrics, "different comparison")
        verify(row, metrics)
        numbers = [int(x) for x in row["numerators"]]
        require(
            len(numbers) == 5 and numbers[1] - numbers[0] == sum(numbers[2:]),
            "invalid level contributions",
        )
        values = [x / (1 << row["denominator_power"]) for x in numbers]
        require(values == row["margin"] + row["by_level"], "unexpected sums")
        for i, vec in enumerate(zip(*row["samples"], strict=True)):
            require(
                math.isclose(
                    math.fsum(vec), values[i], abs_tol=1e-13 * sum(map(abs, vec))
                ),
                "unbalanced cells",
            )
        name, unit = NAMES[field]
        out.append({**row, "name": name, "unit": unit, "phase": STAGE[stage]})
    require(not expected, "missing tests")
    return {
        "counts": counts,
        "rows": out,
        "passes": [r["verdict"]["passed"] for r in (a, b)],
        "total": b["verdict"]["measured"],
        "source": sha(HERE / "matched-terms.json"),
    }


def render(data):
    template = (HERE / "matched.template.html").read_text(encoding="utf8")
    require(template.count("__DATA__") == 1, "invalid template")
    return template.replace(
        "__DATA__",
        json.dumps(
            data, separators=(",", ":"), allow_nan=False, ensure_ascii=False
        ).replace("<", "\\u003c"),
    ).encode()


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    for key in ("original", "matched", "output"):
        cli.add_argument(key, type=Path)
    cli.add_argument("--check", action="store_true")
    a = cli.parse_args()
    raw = render(checked_data(load_counts(a.original, a.matched)))
    if a.check:
        require(raw == a.output.read_bytes(), "changed page")
    else:
        with a.output.open("xb") as fp:
            fp.write(raw)
