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
from patch_dump import PINS

from scripts import trial_corrections as tc


def require(ok):
    if not ok:
        raise ValueError("different endpoint evidence")


def check(folder):
    result = c.load(db.FIXED_878)
    require(tc.audit(db.FIXED_878_HASH, end=878) == 25200)
    incoming = verified(c.load(records(878)[0]), 878)
    for side in ("plus", "minus"):
        for depth in (9, 15):
            require(
                c.digest(folder / f"ep878{side}.depth-{depth}.json")
                == PINS[878, side, depth]
            )
        raw = c.load(folder / f"ep878{side}.json")
        row = result["sides"][side]
        require(
            raw["side"] == side
            and raw["sides"] == {side: row}
            and raw["input_sha256"] == FIELDS[878, side] == result["input_sha256"][side]
            and raw["roundoff_m"] == result["roundoff_m"][side]
            and raw["executor"] == extended_kernel.EXECUTOR
            and row["transport"] == incoming[side]
            and row["incoming"] == incoming[side]["incoming"]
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
        blocks = gzip.decompress((folder / f"tail{side}.json.gz").read_bytes())
        require(hashlib.sha256(blocks).hexdigest() == item["operators"])
        prefix = c.load(folder / f"prefix878{side}.json")
        require(
            all(
                prefix[k] == item[k]
                for k in ("step", "side", "prior", "rates", "original")
            )
        )
        require(len(prefix["terms"]) == 18)
        for a, b in zip(prefix["terms"], item["terms"][:18], strict=True):
            require(
                a
                == {
                    "original": b["original"],
                    "step": b["step"],
                    "previous_scaled": b["absolute"],
                }
            )
        print(side, row["after"]["upper"], row["factor_ppb"], flush=True)


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("folder", type=Path)
    check(p.parse_args().folder)
