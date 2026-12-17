"""Restart the fixed-strength test with residual-checked sparse solves.

Use the same trial acceptance rule as plane.solve(strategy="full").
A failed step changes neither stress nor displacement. Limit the work and
keep converged increments even if the path stops short of full gravity.
"""

import argparse
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "2026-12-16-refinement"))
from advance import Continuation, NoReturn, require


class Crossing(Continuation):
    def iterate(self, seed, s, p, F, alphas, limit):
        require(alphas == [0.0], "expected the original material law")
        v = seed.copy()
        for j in range(limit):
            try:
                gap, res, _, D, _, _ = self.evaluate(v, s, p, F, True)
                if gap < 1e-9:
                    return v, j
                du = self.direction(D, res)
            except NoReturn:
                return
            self.iterations += 1
            for b in range(self.backtracks):
                w = v + du / 2**b
                try:
                    nxt = self.evaluate(w, s, p, F, False)[0]
                except NoReturn:
                    continue
                if (j < 20 and nxt < gap * 20) or nxt < gap * (1 - 1e-4 / 2**b):
                    v = w
                    break
            else:
                return


def main():
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("out", type=Path)
    cli.add_argument("factor", type=float)
    cli.add_argument("steps", type=int)
    cli.add_argument("--prefix", type=Path)
    cli.add_argument("--keep", type=int, default=0)
    cli.add_argument("--budget", type=int, default=1100)
    cli.set_defaults(limit=36, midpoints=False, mode="direct", minimum=65536, growth=2)
    opt = cli.parse_args()
    if (
        opt.out.suffix != ".npz"
        or opt.out.exists()
        or opt.budget < 1
        or not 1 <= opt.steps <= opt.minimum
        or opt.keep < 0
        or bool(opt.prefix) != bool(opt.keep)
        or not 1 <= opt.factor <= 1.35
    ):
        cli.error("invalid fixed-strength path")
    if Crossing(4, 2).run(opt) != 1:
        raise SystemExit("incomplete path")


if __name__ == "__main__":
    main()
