"""Apply the verified response to the incoming history before solving 857."""

import argparse
import json
from fractions import Fraction
from pathlib import Path

import chain_balance as c
import direction_balance as db
from refine_856 import envelope, require

STEP = 857
PRE = c.output(STEP).with_name("transport-857.json")
PRE_HASH = "e0a00d1b2d131c21b562936f45d4073b62220224a278fa4febcb75ee0bd33f4a"
FILE = PRE.with_name("feedback-857.json")
FILE_HASH = "671be2b87247f3a077c0e2d987b67aa0299627fe3e68ebb8754323f64e8a6b8a"


def verified(pre):
    require(c.digest(FILE) == FILE_HASH, "different response data")
    return merge(pre, c.load(FILE))


def merge(pre, proofs):
    require(
        c.digest(PRE) == PRE_HASH
        and pre == c.load(PRE)
        and pre["step"] == STEP
        and pre["prior"] == db.REFINED_856_HASH,
        "different sector estimate",
    )
    require(set(proofs) == set(pre["sides"]) == {"plus", "minus"}, "missing direction")
    f, q = c.integers(c.geometry().load)
    scale = Fraction(f @ f, q * q)
    files = db.prior_files(STEP)
    history = [c.load(files.get(j, c.output(j))) for j in range(831, STEP)]
    sides = {}
    for side, proof in proofs.items():
        require(proof["side"] == side, "wrong side")
        original = pre["sides"][side]
        rows = [v["sides"][side]["outgoing"] for v in history]
        h = envelope(proof, original, rows, scale, step=STEP, head=pre["prior"])
        sides[side] = {
            **original,
            "feedback": proof,
            "sector_incoming": original["incoming"],
            "sector_history_upper": original["history_upper"],
            "incoming": proof["incoming"],
            "history_upper": h,
        }
    return sides


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("folder", type=Path)
    cli.add_argument("--check", action="store_true")
    args = cli.parse_args()
    proofs = {
        s: json.loads((args.folder / f"fb857{s}.json").read_bytes())
        for s in ("plus", "minus")
    }
    sides = merge(c.load(PRE), proofs)
    if args.check:
        require(verified(c.load(PRE)) == sides, "different response")
    else:
        with FILE.open("x", encoding="utf8", newline="\n") as stream:
            json.dump(proofs, stream, indent=2, sort_keys=True)
            stream.write("\n")
    print(c.digest(FILE))
    for side, item in sides.items():
        print(side, item["sector_history_upper"], item["history_upper"])
