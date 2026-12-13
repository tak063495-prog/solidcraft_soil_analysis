"""Bind the C-01 local work channels to the independently archived 75% fields."""

import argparse
import json
import math
from pathlib import Path

import numpy as np
from assess import CAP, GRID, STAGES, History
from boundary_reaction import dyadic
from local_work import KEYS, check, config, read, require, sha
from work_split import FIELD, HERE, LEVELS, NATIVE, PAIRS, POINTS, WINDOW

COMPONENTS = (*KEYS[:5], "roundoff")
RUNS = ("control", "weighted")


def history(source, reference, fields, count):
    """Each accepted coordinate, including those between published samples."""
    previous = np.zeros((POINTS, len(KEYS)))
    samples = []
    seen = 0
    peak = 0.0
    for line in source:
        require(line.endswith(b"\n"), "partial work entry")
        stage, t, values = json.loads(line)
        j, v, w = json.loads(next(reference))
        require(
            stage == j and 0 <= stage < 4 and t == v and len(values) == POINTS,
            "different accepted step",
        )
        actual, channels = zip(*values, strict=True)
        require(list(actual) == w, "different original work")
        row = np.asarray(channels)
        require(
            row.shape == (POINTS, len(KEYS))
            and row.dtype.kind in "fi"
            and np.isfinite(row).all()
            and np.array_equal(row[:, 6], w),
            "invalid local work trace",
        )
        require(
            (row[:, 5:] >= previous[:, 5:]).all()
            and (row[:, 7] == np.floor(row[:, 7])).all(),
            "invalid cumulative slip, work or count",
        )
        same = row[:, 7] == previous[:, 7]
        require(np.array_equal(row[same], previous[same]), "changed inactive point")
        residual = np.abs(row[:, 6] - row[:, :5].sum(axis=1))
        peak = max(peak, float(residual.max()))
        require(peak < 1e-12, "unbalanced local work")
        previous = row
        seen += 1
        if (t * GRID).is_integer():
            samples.append(row)
    require(seen == count and len(samples) == 4 * GRID, "incomplete history")
    next_stage = json.loads(next(reference))[0]
    require(next_stage == 4, "unexpected prefix length")
    data = np.stack(samples)
    for k, key in ((5, "accumulated"), (6, FIELD)):
        require(
            np.array_equal(data[:, :, k], fields.grid(key, GRID)),
            "different sampled " + key,
        )
    return data, peak


def load_run(root, original, n, control):
    path = root / ("control" if control else "weighted") / str(n)
    source = original / str(n)
    report = "opening-pair-75.json" if control else "opening-75.json"
    saved = HERE / report
    require(sha(saved) == NATIVE[report], "unexpected source report")
    ref = read(saved)
    prior = (ref["control"] if control else ref)["levels"][str(n)]
    files = prior["receipt"]
    require(
        all(
            sha(source / name) == files[name]
            for name in (
                "input.json",
                "dissipation.jsonl",
                "fields/manifest.json",
                "result.json",
            )
        ),
        "different original run",
    )
    require(
        read(path / "input.json") == config(n, control)
        and read(path / "options.json")
        == {"full_field_grid": GRID, "dissipation_history": str(path / "local.jsonl")},
        "changed probe settings",
    )
    result = read(path / "result.json")
    original_result = read(source / "result.json")
    expected = original_result | {"stages": original_result["stages"][:4]}
    require(
        result == expected
        and result["complete"]
        and result["stop"] is None
        and [v["stage"] for v in result["stages"]] == list(STAGES[:4])
        and all(
            v["attempts"] <= CAP and v["last_accepted"] == 1 for v in result["stages"]
        ),
        "different stage summary",
    )
    old = History(source / "fields", "native", GRID, original_result["stages"])
    new = History(path / "fields", "native", GRID, result["stages"])
    require(
        old.meta == prior["fields"]
        and new.count == 4 * GRID
        and len(old.meta["fields"]) == 22
        and old.meta["fields"].keys() == new.meta["fields"].keys(),
        "wrong grid",
    )
    for key in old.meta["fields"]:
        before = old.grid(key, GRID)[: 4 * GRID]
        after = new.grid(key, GRID)
        require(
            before.shape == after.shape
            and before.dtype == after.dtype
            and before.tobytes() == after.tobytes(),
            "different prefix field " + key,
        )
    count = sum(v["accepted"] for v in result["stages"])
    with (
        (path / "local.jsonl").open("rb") as rows,
        (source / "dissipation.jsonl").open("rb") as raw,
    ):
        data, peak = history(rows, raw, new, count)
    return data, {
        "accepted": count,
        "trials": sum(v["attempts"] for v in result["stages"]),
        "segments": int(data[-1, :, 7].sum()),
        "recontact_segments": int((data[-1, :, 7] - data[3 * GRID - 1, :, 7]).sum()),
        "max_discrepancy_kpa_m": peak,
        "inputs": {
            name: sha(path / name)
            for name in (
                "input.json",
                "result.json",
                "local.jsonl",
                "fields/manifest.json",
            )
        },
    }


def decomposition(series):
    """Exact integer work identity on the stored binary64 histories."""
    require(
        series.ndim == 5
        and series.shape[:2] == (2, 2)
        and series.shape[2] >= 2
        and series.shape[-1] == len(KEYS)
        and np.array_equal(series[0, :, 0], series[1, :, 0]),
        "different work origins",
    )
    raw, denom = dyadic(series[:, :, :, :, [0, 1, 2, 3, 4, 6]])
    channels = raw[..., :5]
    work = raw[..., 5]
    residual = work - channels.sum(axis=-1)
    pieces = np.concatenate([channels, residual[..., None]], axis=-1)
    gap = work[:, 0, 1:] - work[:, 1, 1:]
    weight = gap.sum(axis=0)[::-1].cumsum(axis=0)[::-1]
    dw = np.diff(pieces[1] - pieces[0], axis=1)
    split = dw * np.stack((weight, -weight))[..., None]
    target = gap[1] ** 2 - gap[0] ** 2
    require(
        np.array_equal(split.sum(axis=(0, 1, 3)), target.sum(axis=0)),
        "unbalanced point terms",
    )
    scale = denom**2

    def out(row):
        return [v / scale for v in row]

    def norms(table):
        return [math.sqrt(sum((v * v).flat) / scale) for v in table]

    pressure = pieces[..., 1]
    fixed = work - (pressure - pressure[:, :, :1])
    return {
        "squared_change": target.sum() / scale,
        "terms": out(split.sum(axis=(0, 1, 2))),
        "norms": norms(gap),
        "pressure_removed_after_start": norms(fixed[:, 0, 1:] - fixed[:, 1, 1:]),
        "by_point": [out(row) for row in split.sum(axis=(0, 1))],
        "by_level": [out(row) for row in split.sum(axis=(1, 2))],
        "by_interval": [
            {"end": i + 1, "terms": out(row)}
            for i, row in enumerate(split.sum(axis=(0, 2)))
            if any(row)
        ],
    }


def audit(root, control, weighted, levels, *, samples=None, full_samples=None):
    build = check(root)
    require(read(root / "build.json") == build, "different build")
    require(tuple(levels) in ((512,), (512, 1024), LEVELS), "unsupported level set")
    result = {
        "revision": build["revision"],
        "executable": build["solver"],
        "build": sha(root / "build.json"),
        "sources": NATIVE,
        "levels": {},
        "pairs": {},
        "components": list(COMPONENTS),
    }
    runs = []
    for n in levels:
        rows = []
        receipts = {}
        for name, folder in zip(RUNS, (control, weighted), strict=True):
            grid, receipts[name] = load_run(root, folder, n, name == "control")
            rows.append(grid)
        pair = np.stack(rows)
        require(
            np.array_equal(pair[0, : 3 * GRID], pair[1, : 3 * GRID]), "before recontact"
        )
        runs.append(pair[:, WINDOW])
        if samples is not None:
            samples[n] = pair[:, WINDOW]
        if full_samples is not None:
            full_samples[n] = pair
        result["levels"][str(n)] = receipts
        print(
            n,
            [
                (k, v["accepted"], v["recontact_segments"], v["max_discrepancy_kpa_m"])
                for k, v in receipts.items()
            ],
        )
    old = read(HERE / "work-split.json")["routes"]["opening-75"]["pairs"]
    for i in range(len(runs) - 1):
        label = PAIRS[LEVELS.index(levels[i])]
        current = decomposition(np.stack(runs[i : i + 2], axis=1))
        require(
            current["squared_change"] == old[label]["squared_change"]
            and all(
                math.isclose(a, b, rel_tol=1e-13)
                for a, b in zip(
                    current["norms"],
                    [old[label]["before_norm"], old[label]["after_norm"]],
                    strict=True,
                )
            ),
            "changed reference norms",
        )
        result["pairs"][label] = current
        print(
            label,
            [v * 1e12 for v in current["terms"]],
            current["pressure_removed_after_start"],
        )
    return result


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    for key in ("work", "control", "weighted", "output"):
        cli.add_argument(key, type=Path)
    cli.add_argument("--levels", nargs="+", type=int, default=LEVELS)
    cli.add_argument("--check", action="store_true")
    a = cli.parse_args()
    data = audit(a.work.resolve(), a.control, a.weighted, tuple(a.levels))
    raw = (json.dumps(data, indent=2, allow_nan=False) + "\n").encode()
    if a.check:
        require(a.output.read_bytes() == raw, "different comparison")
    else:
        with a.output.open("xb") as stream:
            stream.write(raw)
