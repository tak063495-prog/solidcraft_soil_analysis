"""Export the eight fixed trajectories without treating missing intervals as passes."""

import argparse
import json
import math
from fractions import Fraction

from face_balance import DEPTHS, HASHES, HERE, OUT, WINDOWS, digest, load
from face_elastic import OUT as BULK
from face_elastic import PIN, stress_limit
from face_equilibrium import LIMIT

PAGE = OUT.with_suffix(".html")
TEMPLATE = HERE / "face-balance.template.html"
COLUMNS = [
    "rule",
    "side",
    "window",
    "stage",
    "first",
    "last",
    "tested",
    "below_1e-10",
    "peak_step",
    "peak_relative_residual",
    "own_box_confirmed",
    "linear_radius_upper_1e-18_m",
]


def check(row):
    n = row["last"] - row["first"] + 1
    peak = Fraction(*row["peak_squared"])
    if not (
        n == row["tested"] > 0
        and 0 <= row["below"] <= n
        and 0 <= row["enclosed"] <= n
        and row["first"] <= row["peak_step"] <= row["last"]
        and row["peak_ratio"] == math.sqrt(peak)
        and (peak < LIMIT**2) == (row["below"] == n)
        and row["largest_linear_radius_1e-18_m"] >= 0
    ):
        raise ValueError("invalid equilibrium result")


def catalog():
    force = load(OUT)
    bulk = load(BULK)
    if digest(OUT) != PIN or bulk["balance"] != PIN or force["tolerance"] != str(LIMIT):
        raise ValueError("changed balance report")
    rows = []
    for side in HASHES:
        result = bulk["sides"][side]
        if (
            stress_limit(result["max_grid_components"])["principal_abs_upper_kpa"]
            != result["principal_abs_upper_kpa"]
        ):
            raise ValueError("different bulk bound")
        for level in DEPTHS:
            key = str(level)
            case = force["cases"][key][side]
            for window, (a, b) in WINDOWS.items():
                total = case["windows"][window]
                parts = total["stages"]
                if (
                    total["first"] != a
                    or total["last"] != b
                    or any(
                        sum(v[k] for v in parts.values()) != total[k]
                        for k in ("below", "enclosed", "tested")
                    )
                ):
                    raise ValueError("different coverage")
                current = a
                for stage, item in {"all": total, **parts}.items():
                    check(item)
                    if stage != "all":
                        if item["first"] != current:
                            raise ValueError("gap in stage coverage")
                        current = item["last"] + 1
                    rows.append(
                        [
                            key,
                            side,
                            window,
                            stage,
                            *[
                                item[k]
                                for k in (
                                    "first",
                                    "last",
                                    "tested",
                                    "below",
                                    "peak_step",
                                    "peak_ratio",
                                    "enclosed",
                                    "largest_linear_radius_1e-18_m",
                                )
                            ],
                        ]
                    )
                if current != b + 1:
                    raise ValueError("incomplete coverage")
    return {
        "columns": COLUMNS,
        "rows": rows,
        "principal": max(q["principal_abs_upper_kpa"] for q in bulk["sides"].values()),
    }


def render(data):
    raw = json.dumps(data, separators=(",", ":"), allow_nan=False)
    template = TEMPLATE.read_text(encoding="utf-8")
    if "<" in raw or template.count("@@DATA@@") != 1:
        raise ValueError("unsafe data or template")
    return template.replace("@@DATA@@", raw).encode()


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--check", action="store_true")
    args = parser.parse_args()
    result = render(catalog())
    if args.check:
        if PAGE.read_bytes() != result:
            raise ValueError("changed offline report")
    else:
        with PAGE.open("xb") as stream:
            stream.write(result)
