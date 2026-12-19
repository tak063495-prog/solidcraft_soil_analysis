"""Check both directions and record the fixed trial in the history chain."""

import argparse
import json
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "2026-12-16-convergence"))
sys.path.insert(0, str(HERE.parent / "2026-12-12-contact-trace"))

import chain_balance as c
import direction_balance as db
import fast_chain
from endpoint import candidate_field, extended_kernel
from feedback_857 import records, verified
from slip_space import chain_to


def join(folder, data, step=858):
    prefix = {
        858: db.REFINED_857_HASH,
        859: db.FIXED_858_HASH,
        860: db.FIXED_859_HASH,
        861: db.FIXED_860_HASH,
        862: db.FIXED_861_HASH,
        863: db.FIXED_862_HASH,
        864: db.FIXED_863_HASH,
        865: db.FIXED_864_HASH,
        866: db.FIXED_865_HASH,
        867: db.FIXED_866_HASH,
        868: db.FIXED_867_HASH,
        869: db.FIXED_868_HASH,
        870: db.FIXED_869_HASH,
        871: db.FIXED_870_HASH,
        872: db.FIXED_871_HASH,
        873: db.FIXED_872_HASH,
    }[step]
    if chain_to(step - 1)[1] != prefix:
        raise ValueError("different prior endpoint")
    transport = verified(c.load(records(step)[0]), step)
    sources = {}
    rounding = {}
    result = {
        "step": step,
        "source": extended_kernel.EXECUTOR if step >= 862 else fast_chain.REFERENCE,
        "executor": extended_kernel.EXECUTOR if step >= 862 else fast_chain.EXECUTOR,
        "prior": prefix,
        "direction": db.direction_for(step),
        "angular": db.ANGULAR,
        "elastic": c.STRESS,
        "weight_depth": c.WEIGHT_DEPTH,
        "units": c.ATTO,
    }
    sides = {}
    for side in ("plus", "minus"):
        label = "" if step == 858 else str(step)
        d = c.load(folder / f"ep{label}{side}.json")
        if d["side"] != side or any(d[k] != v for k, v in result.items()):
            raise ValueError("incompatible proof")
        _, sources[side] = candidate_field(data / f"surface-{side}.npz", step, side)
        rounding[side] = d["roundoff_m"]
        row = d["sides"][side]
        if (
            sources[side] != d["input_sha256"]
            or not 0 <= rounding[side] < 1e-18
            or not row["fixed_correction"]
            or row["after"]["status"] != "below"
            or row["after"]["upper"] >= 10**8
            or not 0 <= row["factor_ppb"] < 10**9
            or row["change_upper"] + row["corrected_error_upper"] > c.BOX * c.ATTO
        ):
            raise ValueError("uncertified endpoint")
        if not (
            len(row["correction"]) == 600
            and all(type(t) is int for t in row["correction"])
            and 0 <= row["after"]["lower"] <= row["after"]["upper"]
            and row["transport"] == transport[side]
            and row["incoming"] == transport[side]["incoming"]
            and row["corrected_error_upper"] > 0
            and row["transport"]["history_upper"] == row["after"]["history_upper"]
            and row["record"]
            == (transport[side] if step >= 862 else db.certificate(step)[side])[
                "record"
            ]
        ):
            raise ValueError("inconsistent proof details")
        sides[side] = row
    return {**result, "input_sha256": sources, "roundoff_m": rounding, "sides": sides}


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("folder", type=Path)
    p.add_argument("data", type=Path)
    p.add_argument(
        "--step",
        choices=range(858, 874),
        type=int,
        default=858,
    )
    p.add_argument("--check", action="store_true")
    opts = p.parse_args()
    out = c.output(opts.step).with_name(f"fixed-{opts.step}.json")
    result = join(opts.folder, opts.data, opts.step)
    if opts.check:
        if c.load(out) != result or c.digest(out) != getattr(
            db, f"FIXED_{opts.step}_HASH"
        ):
            raise ValueError("different proof")
    else:
        with out.open("x", encoding="utf8", newline="\n") as f:
            json.dump(result, f, sort_keys=True, indent=2, allow_nan=False)
            f.write("\n")
    print(c.digest(out))
