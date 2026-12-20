"""Check the absolute-transfer sums against all 25 archived nodal bounds."""

import argparse
import hashlib
import json
import sys
from fractions import Fraction
from math import isqrt
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "2026-12-12-contact-trace"))
import chain_balance as c
import direction_balance as db
from feedback_857 import records, verified
from refine_856 import envelope


def require(ok):
    if not ok:
        raise ValueError("different transport audit")


def replace_square(after, old, new):
    """Keep every old cross term, replacing only the squared history term.

    The previous history norm was rounded up. Subtract a lower bound for
    its square, never the square of the rounded upper bound. The caller
    verifies containment of all nodal bounds before this substitution.
    """
    require(
        0 <= new <= old == after["history_upper"]
        and after["mixed_upper"] == after["upper"]
    )
    square = after["mixed_upper"] ** 2 - max(0, old - 1) ** 2 + new**2
    require(square >= 0)
    floor = isqrt(square)
    return min(after["upper"], floor + int(floor * floor < square))


def check(work):
    files = db.prior_files(877)
    history = [c.load(files.get(j, c.output(j))) for j in range(831, 877)]
    f, q = c.integers(c.geometry().load)
    scale = Fraction(f @ f, q * q)
    report = []
    for step in range(864, 878):
        raw = c.load(records(step)[0])
        original = verified(raw, step)
        for side in ("plus", "minus"):
            path = work / f"abs{step}{side}.json"
            blob = path.read_bytes()
            item = json.loads(blob)
            rawside = raw["sides"][side]
            old = original[side]
            rates = item["rates"]
            require(
                item["side"] == side and item["original"] == rawside["history_upper"]
            )
            require(
                all(
                    0 <= x <= y
                    for x, y in zip(rates, rawside["factors_ppb"], strict=True)
                )
            )
            rows = [
                record["sides"][side]["outgoing"] for record in history[: step - 831]
            ]
            value = envelope(item, rawside, rows, scale, step=step, head=raw["prior"])
            worst = max(
                Fraction(x, y)
                for x, y in zip(item["incoming"], old["incoming"], strict=True)
            )
            print(step, side, value, old["history_upper"], float(worst), flush=True)
            require(worst <= 1)
            if step == 877:
                after = json.loads((HERE / "diagnostic.json").read_bytes())["sides"][
                    side
                ]["after"]
            else:
                after = history[step - 831]["sides"][side]["after"]
            force = replace_square(after, old["history_upper"], value)
            report.append(
                {
                    "mixed": force,
                    "step": step,
                    "side": side,
                    "prior": raw["prior"],
                    "sha256": hashlib.sha256(blob).hexdigest(),
                    "upper": value,
                    "previous": old["history_upper"],
                    "largest_ratio": [worst.numerator, worst.denominator],
                }
            )
    return report


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("work", type=Path)
    cli.add_argument("--out", type=Path)
    opt = cli.parse_args()
    data = check(opt.work)
    if opt.out:
        with opt.out.open("x", newline="\n") as fp:
            json.dump(data, fp, indent=2)
            fp.write("\n")
    else:
        require(data == json.loads((HERE / "transfer.json").read_bytes()))
    require(all(row["largest_ratio"][0] <= row["largest_ratio"][1] for row in data))
