"""Original 6,400-element plane model with a choice of positive triangle rules."""

import argparse
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "2026-12-16-refinement"))
from advance import Continuation, plane, require

__all__ = ["HERE", "Continuation", "model", "plane", "require"]


def model(rule):
    return Continuation(4, rule if rule == "vertex" else int(rule))


def main():
    p = argparse.ArgumentParser()
    p.add_argument("out", type=Path)
    p.add_argument("--rule", choices=("vertex", "2", "4", "5"), default="2")
    p.add_argument("--steps", type=int, default=16)
    p.add_argument("--prefix", type=Path)
    p.add_argument("--keep", type=int, default=0)
    p.add_argument("--budget", type=int, default=1100)
    p.add_argument("--mode", choices=("direct", "damped", "both"), default="direct")
    p.add_argument("--growth", type=float, default=2.0)
    p.add_argument("--minimum", type=int, default=65536)
    p.add_argument("--limit", type=int, default=36)
    opt = p.parse_args()
    require(
        not opt.out.exists()
        and 0 < opt.steps <= opt.minimum
        and 0 <= opt.keep
        and 1.0 <= opt.growth <= 2.0
        and bool(opt.keep) == bool(opt.prefix),
        "invalid run",
    )
    opt.factor = 1.35
    opt.midpoints = False
    if model(opt.rule).run(opt) != 1:
        raise SystemExit("incomplete path")


if __name__ == "__main__":
    main()
