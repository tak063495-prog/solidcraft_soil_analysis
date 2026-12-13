"""Build an offline inspector for normal nodal loads on partially open C-02 faces."""

import argparse
import json
from pathlib import Path

import numpy as np
from normal_load import SHAPE_NORM, distance
from normal_load_history import HERE, TARGET, enclosure
from opening_history import HASHES, NAMES, digest
from pressure_band import read_rows


def require(condition, message):
    if not condition:
        raise ValueError(message)


def source():
    saved = json.loads((HERE / "normal-load.json").read_bytes())
    require(
        saved["target"] == TARGET
        and saved["reference_depth"] == 8
        and saved["envelope_sha256"] == digest(HERE / "pressure-band.csv"),
        "different reference",
    )
    values = json.loads((HERE / "normal-load-values.json").read_bytes())
    csv = read_rows("normal-load.csv")
    require(len(csv) == 364, "missing rows")
    bands = {(v["side"], int(v["step"])): v for v in read_rows("pressure-band.csv")}
    result = {}
    for side, hashes in HASHES.items():
        report = saved["sides"][side]
        ids = report["nodes"]
        xy = report["xy_m"]
        require(
            len(set(ids)) == 25
            and all(type(n) is int and n >= 0 for n in ids)
            and set(map(tuple, xy))
            == {(x / 4, y / 4) for x in range(5) for y in range(5)}
            and tuple(report["hashes"].values()) == hashes,
            "wrong mesh or source",
        )
        rows = []
        partial = [v for v in csv if v["side"] == side]
        for row, (step, est, sample) in zip(partial, values[side], strict=True):
            f = np.array(est)
            q = np.array(sample)
            radius = float(row["radius_kn"])
            prior = bands[side, step]
            require(
                int(row["step"]) == step and row["stage"] == prior["stage"] in NAMES,
                "wrong increment",
            )
            bounds = distance(f, q, radius)
            enclosure(f, radius / SHAPE_NORM, np.array(xy), prior)
            keys = ("error_min_kn", "error_max_kn", "relative_min", "relative_max")
            np.testing.assert_allclose(
                bounds, [float(row[k]) for k in keys], rtol=1e-12, atol=1e-14
            )
            peak = int(np.argmax(abs(q - f)))
            require(
                ids[peak] == int(row["node"])
                and abs((q - f)[peak] - float(row["difference_kn"])) < 1e-13,
                "wrong peak",
            )
            rows.append(
                {
                    "step": step,
                    "stage": row["stage"],
                    "force": est,
                    "sample": sample,
                    "peak": peak,
                    "bounds": bounds,
                    "radius": radius,
                }
            )
        require(
            len(rows) == 182
            and [r["step"] for r in rows] == sorted(n for s, n in bands if s == side),
            "wrong step sequence",
        )
        result[side] = {"ids": ids, "xy": xy, "rows": rows}
    require(
        [r["step"] for r in result["plus"]["rows"]]
        == [r["step"] for r in result["minus"]["rows"]]
        and result["plus"]["ids"] == result["minus"]["ids"],
        "different histories",
    )
    return result


def render():
    data = json.dumps(source(), allow_nan=False, separators=(",", ":")).replace(
        "<", r"\u003c"
    )
    template = (HERE / "normal-load-template.html").read_text(encoding="utf8")
    require(template.count("__LOADS__") == 1, "missing data slot")
    return template.replace("__LOADS__", data).encode("utf8")


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("output", type=Path)
    cli.add_argument("--check", action="store_true")
    args = cli.parse_args()
    body = render()
    if args.check:
        require(body == args.output.read_bytes(), "different page")
    else:
        with args.output.open("xb") as stream:
            stream.write(body)
