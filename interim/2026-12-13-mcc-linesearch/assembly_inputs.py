"""Reunite the two independent P20 probe batches in original quadrature order."""

import hashlib
import json
from pathlib import Path

import numpy as np
from batch import HERE, LEVELS, ORDER, STRESS, check, require, sha
from doubling import CONTROL
from entry_doubling import SOURCE, source
from other_points import EXCLUDE, TRIALS, geometry, other_inputs, records
from study import payload

TRACKED = "f7c513e26110e2db14710e723a887024da0afc2849c543019cb1f738888aeef4"
REMAINING = "123865ef168a3efb57fbe08ece5b1f6e768bf5ad83b15da1ab06dfe68e3ad2a2"


def verified(path, digest):
    require(sha(path) == digest, "different " + path.name)
    return json.loads(path.read_bytes())


def arrays(calls, ledger, files, choices, factor_one=None):
    selection = verified(choices, ledger["selection_sha256"])
    require(
        len(selection) == len(calls)
        and all(
            c["id"] == item["id"]
            and c["point"] == item["point"]
            and c["factor"] in LEVELS
            for c, item in zip(selection, calls, strict=True)
        ),
        "different point selection",
    )
    factors = np.array([v["factor"] for v in selection])
    output = {}
    for factor in (*LEVELS, *CONTROL):
        if factor == 1 and factor_one is not None:
            rows = factor_one
        else:
            path = files(factor)
            record = ledger["levels"][str(factor)]
            cases = [dict(r, count=r["count"] * factor) for r in calls]
            raw = path.read_bytes()
            require(
                hashlib.sha256(payload(cases)).hexdigest() == record["inputs"]
                and hashlib.sha256(raw).hexdigest() == record["outputs"],
                "changed " + path.name,
            )
            rows = check(cases, raw)
        require(all(row["error"] is None for row in rows), "failed probe")
        values = np.array([row["update"]["state"][STRESS] + row[ORDER] for row in rows])
        require(
            values.shape == (len(calls), 42) and np.isfinite(values).all(),
            "invalid fields",
        )
        if factor in (1, 16, 128, 256):
            output[factor] = values
        if factor == 1:
            output["selected"] = np.zeros_like(values)
        mask = factors == factor
        output["selected"][mask] = values[mask]
    return output


def merge(tracked, other):
    n = len(TRIALS)
    included = np.isin(np.arange(1296), EXCLUDE)
    shape = tracked.shape[1:]
    joined = np.empty((n, 1296, *shape), dtype=tracked.dtype)
    joined[:, included] = tracked.reshape(n, len(EXCLUDE), *shape)
    joined[:, ~included] = other.reshape(n, 1296 - len(EXCLUDE), *shape)
    return joined


def load(inputs: Path, archives: Path, small: Path, remaining: Path):
    meta = verified(HERE / "entry-doubling.json", TRACKED)
    large = verified(HERE / "other-points.json", REMAINING)
    geom = geometry(inputs)
    require(
        np.array_equal(geom["live"], np.arange(48)), "different active point numbering"
    )
    items, exponents, parents = other_inputs(inputs, archives)
    require(parents == large["parents"], "different archived parents")
    require(
        [r["id"] for r in items]
        == [f"{t}/{i}" for t in TRIALS for i in range(1296) if i not in EXCLUDE],
        "wrong predictor order",
    )
    calls, original = source()
    info = list(map(json.loads, (SOURCE / "entry.jsonl").read_bytes().splitlines()))
    separate = arrays(
        [r for r, _ in calls],
        meta,
        lambda factor: (
            small
            / (
                ("reference-" if factor in CONTROL else "entry-")
                + str(factor)
                + ".jsonl"
            )
        ),
        small / "selection.json",
        original,
    )
    others = arrays(
        items,
        large,
        lambda f: remaining / f"other-{f}.jsonl",
        remaining / "selected.json",
    )
    all_exponents = merge(
        np.array([r["physical_stress_exponent"] for r in info]), np.array(exponents)
    )
    values = {name: merge(separate[name], others[name]) for name in separate}
    return geom, all_exponents, values, records()


def load_at_predictor(geom, start, verdict):
    iterations = verdict["iterations"]
    level = start["lambda_before"] + start["width_m"] * start["predictor_secant_lambda"]
    require(
        iterations[0] == {"repartition": 4} and level == iterations[1]["load"],
        "different predictor",
    )
    external = geom["base"] + (1 - level) * geom["hold"]
    return (
        external[geom["free"]],
        max(float(np.linalg.norm(external)), 1.0),
        iterations[1]["relative_force"],
    )
