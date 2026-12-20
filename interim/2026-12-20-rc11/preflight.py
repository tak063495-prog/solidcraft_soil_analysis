"""Re-evaluate incoming loads and tangent bounds without claiming a solution."""

import argparse
import json
from pathlib import Path

from dual import SCALE, norms, orient
from history import c, db, integrate, np, records, require, verified

# isort: split
from paired_inverse import enclosure
from products import certified_weights

HERE = Path(__file__).resolve().parent


def evaluate(work, step=882):
    pre = c.load(records(step)[0])
    proof = verified(pre, step)
    require(pre["prior"] == db.fixed_prefix(step))
    out = {}
    for side, source in proof.items():
        fresh = integrate(work, step, side)
        require(fresh == source["feedback"])
        path = work / f"term{step}{side}.json"
        term = c.load(path)
        require(
            term["side"] == side
            and term["record"] == source["record"]
            and term["step"] == step
            and term["prior"] == pre["prior"]
        )
        C = orient(np.asarray(term["center"], object))
        E = np.asarray(term["radius"], object)
        rate, box = enclosure(C, E, np.full(len(E), SCALE, object))
        # This is a unit input. No endpoint quadrature, displacement
        # inclusion, or force balance follows from this contraction.
        out[side] = {
            "history_upper": fresh["history_upper"],
            "operators": fresh["operators"],
            "terminal_sha256": c.digest(path),
            "direct_ppb": certified_weights(norms(C) + E)[0],
            "preconditioned_ppb": rate,
            "unit_response_ppb": (max(box) * 10**9 + SCALE - 1) // SCALE,
        }
        print(step, side, out[side], flush=True)
    return {"step": step, "prior": pre["prior"], "sides": out, "history_only": True}


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("work", type=Path)
    p.add_argument("--out", type=Path)
    p.add_argument("--step", type=int, choices=(882, 883), default=882)
    args = p.parse_args()
    result = evaluate(args.work, args.step)
    if args.out:
        with args.out.open("x", newline="\n") as fp:
            json.dump(result, fp, indent=2, allow_nan=False)
            fp.write("\n")
    else:
        folder = HERE if args.step == 882 else HERE.parent / "2026-12-20-rc12"
        require(result == c.load(folder / "preflight.json"))
