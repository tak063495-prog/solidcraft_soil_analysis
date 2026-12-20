"""Verify archived forces and displacement corrections without rerunning quadrature."""

import argparse
import gzip
import hashlib
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE.parent.parent), str(HERE.parent / "2026-12-16-accuracy")]
from endpoint import FIELDS, c, db, extended_kernel
from feedback_857 import records, verified
from history import integrate
from patch_dump import PINS

from scripts import trial_corrections as tc


def require(ok):
    if not ok:
        raise ValueError("different endpoint evidence")


def check(folder):
    require(tc.audit(db.FIXED_880_HASH, end=880) == 27600)
    for step in (879, 880):
        audit(folder, step)


def audit(folder, step):
    result = c.load(db.FIXED_FILES[step][0])
    require(c.digest(db.FIXED_FILES[step][0]) == db.FIXED_FILES[step][1])
    incoming = verified(c.load(records(step)[0]), step)
    for side in ("plus", "minus"):
        for depth in (9, 14):
            require(
                c.digest(folder / f"ep{step}{side}.depth-{depth}.json")
                == PINS[step, side, depth]
            )
        raw = c.load(folder / f"ep{step}{side}.json")
        row = result["sides"][side]
        require(
            raw["side"] == side
            and raw["input_sha256"] == FIELDS[step, side]
            and raw["executor"] == extended_kernel.EXECUTOR
            and row["transport"] == incoming[side]
            and row["incoming"] == incoming[side]["incoming"]
        )
        if step == 879:
            require(
                raw["sides"] == {side: row}
                and raw["input_sha256"] == result["input_sha256"][side]
                and raw["roundoff_m"] == result["roundoff_m"][side]
            )
        else:
            previous = raw["sides"][side]
            trial = c.load(HERE / "diagnostic.json")
            shift = c.load(HERE / f"shift-{side}.json")
            updated = c.load(folder / f"accepted{side}.json")
            require(
                c.digest(folder / f"ep{step}{side}.json")
                == trial["sides"][side]["sha256"]
                and previous["transport"] == incoming[side]
                and previous["after"]["upper"] >= 10**8
                and previous["after"]["status"] == "unresolved"
                and updated == {**shift, "row": row}
                and shift["side"] == side
                and shift["sha256"] == result["input_sha256"][side]
                and shift["roundoff_m"] == result["roundoff_m"][side]
                and 0 < row["shift_upper"]
                and 0 < sum(row["shift_force"])
                and row["after"]["history_upper"]
                <= row["after"]["combined_history_shift_upper"]
                and row["after"]["upper"] < 10**8
            )
        for key in (
            "step",
            "prior",
            "units",
            "source",
            "executor",
            "direction",
            "angular",
            "elastic",
            "weight_depth",
        ):
            require(raw[key] == result[key])
        item = incoming[side]["feedback"]
        blocks = gzip.decompress((folder / f"dest{step}{side}.json.gz").read_bytes())
        require(hashlib.sha256(blocks).hexdigest() == item["operators"])
        require(item["target_only"] and item == integrate(folder, step, side))
        if step == 879:
            broad = integrate(folder, step, side, uniform=True)
            compare = {"plus": 91220345, "minus": 91225229}
            require(broad["history_upper"] == compare[side] > item["history_upper"])
        print(side, row["after"]["upper"], row["factor_ppb"], flush=True)


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("folder", type=Path)
    check(p.parse_args().folder)
