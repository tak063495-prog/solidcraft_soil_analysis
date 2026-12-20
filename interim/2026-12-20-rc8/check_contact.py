"""Check the trial at 877 separately from the previously accepted endpoints."""

import argparse
import gzip
import hashlib
import json
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE.parent.parent), str(HERE.parent / "2026-12-16-accuracy")]
from endpoint import FIELDS, extended_kernel
from join_endpoint import db, records, verified
from patch_dump import PINS

from scripts import trial_corrections as tc

DIGEST = "4ab39fc211c26f61dfe9af7a391a40c1fa9254f023c9ca6616c05e78b63efc8f"


def sha(raw):
    return hashlib.sha256(raw).hexdigest()


def require(ok):
    if not ok:
        raise ValueError("inconsistent shifted candidate")


def verify_shift(side, a, b, free, row, prior):
    from fractions import Fraction
    from math import ceil

    from chain_bounds import history_ratio
    from endpoint import c
    from recenter import ATTO, chain_to

    info = json.loads((HERE / f"shift-{side}.json").read_bytes())
    g = c.geometry()
    require(np.array_equal(free, np.isnan(g.constraint)))
    original, _ = c.move(a, free, row["correction"])
    field = b.copy()
    field[free] = info["field"]
    require(
        np.isfinite(field).all()
        and sha(field.astype("<f8").tobytes()) == info["sha256"]
    )
    require(info["step"] == 877 and info["prior"] == prior and info["side"] == side)

    def gap(x, y):
        return ceil(
            max(abs(Fraction(i) - Fraction(j)) for i, j in zip(x, y, strict=True))
            * ATTO
        )

    require(
        info["shift_upper"] == gap(original, field)
        and info["change_upper"] == gap(a, field)
    )
    require(
        info["distance_upper"] == info["shift_upper"] + row["corrected_error_upper"]
    )
    require(info["change_upper"] + info["distance_upper"] < ATTO * c.BOX)
    require(info["original"] == row["after"]["upper"] and chain_to(876)[1] == prior)
    inc = info["increment"]
    require(len(inc) == 25 and all(type(x) is int and x >= 0 for x in inc))
    f, d = c.integers(g.load)
    scale = Fraction(f @ f, d * d)
    after = info["after"]
    require(
        after["history_upper"]
        == history_ratio(np.array(row["incoming"], object) + inc, scale)
    )
    require(
        after["upper"] == min(after["mixed_upper"], after["sum_upper"])
        and after["status"] == "below"
        and 0 <= after["lower"] <= after["upper"] < 10**8
    )
    print(side, after["upper"], info["shift_upper"])


def check(folder):
    raw = gzip.decompress((HERE / "fields.bin.gz").read_bytes())
    previous = gzip.decompress(tc.WITNESS.read_bytes())
    if sha(raw) != DIGEST or sha(previous) != tc.DIGEST or raw[:750] != previous[:750]:
        raise ValueError("different displacement witness")
    fields = np.frombuffer(raw, dtype="<f8", offset=750).reshape(2, 2, 20, 750)
    if (
        fields[:, :, :-1].tobytes() != previous[750:]
        or tc.audit(db.FIXED_876_HASH) != 22800
    ):
        raise ValueError("changed earlier displacement")
    prior = records(877)[0]
    incoming = verified(json.loads(prior.read_bytes()), 877)
    results = {}
    for i, side in enumerate(("plus", "minus")):
        for depth in (9, 15):
            if (
                sha((folder / f"ep877{side}.depth-{depth}.json").read_bytes())
                != PINS[877, side, depth]
            ):
                raise ValueError("different moment archive")
        blob = (folder / f"ep877{side}.json").read_bytes()
        doc = json.loads(blob)
        a, b = fields[i, :, -1]
        if not (
            doc["step"] == 877
            and doc["side"] == side
            and doc["prior"] == db.FIXED_876_HASH
            and doc["source"] == doc["executor"] == extended_kernel.EXECUTOR
            and doc["input_sha256"] == FIELDS[877, side] == sha(b.tobytes())
            and doc["direction"] == db.direction_for(877)
            and doc["units"] == tc.UNIT
        ):
            raise ValueError("different input")
        row = doc["sides"][side]
        tc.check_vector(a, b, raw[:750], row, doc["roundoff_m"])
        after = row["after"]
        if not (
            row["transport"] == incoming[side]
            and row["incoming"] == incoming[side]["incoming"]
            and row["fixed_correction"] is True
            and after["depth"] == 15
            and after["history_upper"] == incoming[side]["history_upper"]
            and 0 <= after["lower"] < 10**8 <= after["upper"]
            and after["status"] == "unresolved"
            and 0 <= row["factor_ppb"] < 10**9
        ):
            raise ValueError("different assessment")
        verify_shift(side, a, b, np.frombuffer(raw[:750], bool), row, doc["prior"])
        results[side] = {
            "sha256": sha(blob),
            "after": after,
            "factor_ppb": row["factor_ppb"],
        }
    return {"step": 877, "prior": db.FIXED_876_HASH, "sides": results}


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("folder", type=Path)
    cli.add_argument("--out", type=Path)
    opt = cli.parse_args()
    info = check(opt.folder)
    if opt.out:
        with opt.out.open("x", newline="\n") as fp:
            json.dump(info, fp, indent=2, allow_nan=False)
            fp.write("\n")
    elif info != json.loads((HERE / "diagnostic.json").read_bytes()):
        raise ValueError("different evidence")
    print(
        "Checked 22,800 prior and 1,200 trial corrections. Both original trials unresolved. Shifted force checked at 877."
    )
