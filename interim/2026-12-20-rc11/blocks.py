"""Use the midpoint of the radial and transverse derivative intervals.

The tangential part of the contact slip Jacobian at step i is
a e e^T + b (I-e e^T), with a in {0,1}, b in [0,loss].
The pressure term uses the same indicator a as the radial projection.
If the previous step is certainly sliding, b >= 1-rho.
"""

import argparse
import gzip
import json
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "2026-12-20-rc9"))
import tail
from tail import B, sr, up


def include(now, ids, q, err, i, loss, center, tangent, R, S, E, F, rho):
    certain = sr.definite(q[: i + 2], err)
    lower = B - rho[i - 1] if i and sr.definite(q[: i + 1], err) else 0
    hi = loss[i]
    if not 0 <= lower <= hi <= B:
        raise ValueError("invalid loss interval")
    mid = (lower + hi) // 2
    # center represents the normal part at scale 2 B^2. The transverse
    # projection uses scale B^2. Flooring each of the four entries adds
    # < 2 / (2 B^2) per block, covered by one error unit at scale B.
    a = 2 if certain else 1
    now.center[ids] += (a * B * center + 4 * mid * tangent) // (2 * B)
    # For an uncertain active set, |a_true - 1/2| is always 1/2.
    radial = E if certain else up(B * R + E, 2)
    now.error[ids] += radial + (hi - mid) * S + up(mid * F, B) + 1


def generate(base, side, step):
    data = tail.generate(base, side, step, destination=True, include=include)
    data["centered"] = True
    return data


if __name__ == "__main__":
    cli = argparse.ArgumentParser()
    cli.add_argument("base", type=Path)
    cli.add_argument("side", choices=("plus", "minus"))
    cli.add_argument("step", type=int)
    cli.add_argument("out", type=Path)
    args = cli.parse_args()
    data = generate(args.base, args.side, args.step)
    with args.out.open("xb") as fp:
        fp.write(
            gzip.compress(json.dumps(data, separators=(",", ":")).encode(), mtime=0)
        )
