"""Audit transfer of shear-stage work into the 80% opening experiment."""

import argparse
import math
from pathlib import Path

import numpy as np
from boundary_reaction import dyadic
from current_audit import replay
from dissipation_carry import measure as carry
from opening_work import GRID, KEYS, START, measure
from paired_floor import (
    PAIRED,
    checked_pair,
    output,
    shear_output,
    with_shear,
)
from recontact_floor import same_prefix
from reload_pair_audit import stage_verdict
from uniform import HERE, LEVELS, read, require, save, sha

LOADING = HERE / "loading-floor.json"


def checked_loading(work):
    prior = checked_pair(work)
    data = read(LOADING)
    require(
        data["driver_sha256"] == prior["driver_sha256"]
        and data["baseline_sha256"] == sha(PAIRED)
        and data["verdict"] == stage_verdict(data)
        and data["verdict"]["complete"],
        "inconsistent shear experiment",
    )
    for n in LEVELS:
        p = shear_output(work, n) / "input.json"
        require(
            read(p) == with_shear(n)
            and sha(p) == data["levels"][str(n)]["input_sha256"],
            "unexpected shear input",
        )
        same_prefix(data["comparisons"][str(n)], "shear")
    return data


def split_change(rows):
    """Break the inter-level difference into entry and within-opening parts."""
    require(
        rows.shape == (3, GRID + 1, 32), "expected a shear endpoint and 256 samples"
    )
    integers, scale = dyadic(rows)
    result = {"denominator_power_of_two": 2 * (scale.bit_length() - 1)}
    for index, label in enumerate(("coarse", "fine")):
        delta = integers[index + 1] - integers[index]
        prior = delta[0]
        during = delta[1:] - prior
        before2 = GRID * sum(prior**2)
        inside2 = sum((during**2).flat)
        dot = sum((prior * during).flat)
        full2 = sum((delta[1:] ** 2).flat)
        require(before2 + 2 * dot + inside2 == full2, "incorrect work split")
        result[label] = {
            "entry_squared": str(before2),
            "increment_squared": str(inside2),
            "entry_increment_dot": str(dot),
            "whole_squared": str(full2),
            "entry_norm": math.sqrt(before2 / scale**2),
            "increment_norm": math.sqrt(inside2 / scale**2),
            "whole_norm": math.sqrt(full2 / scale**2),
            "cosine": (
                dot / math.sqrt(before2 * inside2) if before2 and inside2 else None
            ),
        }
    return result


def transport(work, report, where, opening):
    data = read(report)
    require(opening["source_sha256"] == sha(report), "wrong work study")
    histories = [replay(where(work, n), data["levels"][str(n)]) for n in LEVELS]
    result = {}
    for key in KEYS:
        scores = opening["metrics"][key]
        rows = np.stack(
            [h.grid(key, GRID)[START - 1 : START + GRID] for h in histories]
        )
        split = split_change(rows)
        for k in ("coarse", "fine"):
            require(
                math.isclose(
                    split[k]["entry_norm"],
                    math.sqrt(GRID) * scores["entry"][k + "_norm"],
                    rel_tol=1e-12,
                )
                and math.isclose(
                    split[k]["whole_norm"], scores["stage"][k + "_norm"], rel_tol=1e-12
                ),
                "changed shear or opening differences",
            )
        result[key] = split
    return result


def compare(work):
    source = checked_loading(work)
    previous = read(HERE / "opening-work.json")["after"]
    new = measure(work, LOADING, shear_output)
    result = {
        "paired_sha256": sha(PAIRED),
        "loading_sha256": sha(LOADING),
        "paired_split": transport(work, PAIRED, output, previous),
        "loading_split": transport(work, LOADING, shear_output, new),
        "opening": new,
        "subsequent_dissipation": carry(work, LOADING, shear_output),
    }
    require(source == checked_loading(work), "changed loading trial")
    return result


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("work", type=Path)
    cli.add_argument("output", type=Path)
    args = cli.parse_args()
    save(args.output, compare(args.work.resolve()))
