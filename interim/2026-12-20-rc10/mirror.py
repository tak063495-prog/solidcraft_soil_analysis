"""Account for each slip increment on the same continuous surface."""

import argparse
import json

from p8 import HERE, Path, check, fields, hashlib, np, require, setup, solve, sp


def audit(work, base, side, last, degree, rule, save):
    path = work / f"{rule}{degree}{side}.npz"
    if save:
        data, state, layout = solve(side, degree, rule, 1024)
        with path.open("xb") as fp:
            np.savez_compressed(fp, u=data, side=side, degree=degree, rule=rule)
    else:
        state, layout = setup(side, degree, rule)
        with np.load(path) as z:
            data = z["u"]
            require(
                (str(z["side"]), int(z["degree"]), str(z["rule"]))
                == (side, degree, rule),
                "wrong input",
            )
    require(data.shape == (196, 750), "incomplete shear")
    ratios = check(data, state)
    print("shear", side, degree, rule, max(ratios), flush=True)
    frames, head = fields(base, side, last, data[: last - 828], layout)
    rows = []
    for a, b, d in [(830, 832, 10), (833, 845, 9), (846, last, 7)]:
        for row in sp.band(frames, a, b, d):
            trial = sp.refine(frames, row)
            rows.append(trial)
            if (
                trial["field"]["status"] != "below"
                or trial["signed"]["status"] != "below"
            ):
                print(
                    "exception",
                    side,
                    row["step"],
                    trial["field"],
                    trial["signed"],
                    flush=True,
                )
        print("range", side, a, b, flush=True)
    require([u["step"] for u in rows] == list(range(830, last + 1)), "range")
    return {
        "side": side,
        "chain": head,
        "last": last,
        "degree": degree,
        "rule": rule,
        "points": len(state[5]),
        "sha256": hashlib.sha256(path.read_bytes()).hexdigest(),
        "residual": ratios,
        "steps": rows,
    }


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("work", type=Path)
    p.add_argument("base", type=Path)
    p.add_argument("side", choices=("plus", "minus"))
    p.add_argument("--last", type=int, default=878)
    p.add_argument("--degree", type=int, default=8)
    p.add_argument(
        "--rule",
        choices=("single", "mirror", "split", "double", "quarter"),
        default="mirror",
    )
    p.add_argument("--save", action="store_true")
    p.add_argument("--output", type=Path, default=HERE)
    args = p.parse_args()
    file = args.output / f"{args.rule}{args.degree}{args.side}.json"
    item = audit(**{k: v for k, v in vars(args).items() if k != "output"})
    if args.save:
        with file.open("x", newline="\n") as fp:
            json.dump(item, fp, allow_nan=False, indent=2)
            fp.write("\n")
    else:
        require(item == json.loads(file.read_bytes()), "changed results")
