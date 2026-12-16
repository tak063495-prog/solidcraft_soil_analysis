"""Consistent material subincrements at fixed geometry and strength."""

import argparse
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "2026-12-16-refinement"))
from advance import Continuation, plane, require


def update(old, strain, factor, n, *, tangent):
    require(type(n) is int and 1 <= n <= 64, "invalid partition")
    if n == 1:
        return plane.return_map(old + strain @ plane.CE.T, factor, tangent=tangent)
    D = np.zeros((len(old), 4, 3)) if tangent else None
    block = plane.CE / n
    ds = strain @ block.T
    stress = old
    for _ in range(n):
        # The transverse normal stress is an independent history variable.
        stress, D, count = plane.return_map(
            stress + ds,
            factor,
            tangent=tangent,
            trial_jac=(D + block) if tangent else None,
        )
    return stress, (D[:, :3] if tangent else None), count


class Partitioned(Continuation):
    def __init__(self, start, parts):
        super().__init__(4, 2)
        self.start = start
        self.parts = parts

    def number(self, p):
        return self.parts if p > self.start else 1

    def path_metadata(self, rows):
        return {"partitions": np.array([self.number(r[0]) for r in rows], int)}

    def evaluate(self, v, prior, load, F, tangent):
        st = (self.B @ v).reshape(-1, 3)
        stress, D, plastic = update(prior, st, F, self.number(load), tangent=tangent)
        r = self.BT @ (self.w * stress[:, :3]).ravel() - load * self.load
        return (
            np.linalg.norm(r) / self.norm,
            r,
            stress,
            D,
            plastic,
            np.linalg.norm(st, axis=1).max(),
        )

    def stage(self, v, prior, load, F, alpha, tangent):
        try:
            norm, res, _, D, _, _ = self.evaluate(v, prior, load, F, tangent)
        except plane.NoReturn:
            return super().stage(v, prior, load, F, alpha, tangent)
        if alpha:
            stress = prior + (self.B @ v).reshape(-1, 3) @ plane.CE.T
            re = self.BT @ (self.w * stress[:, :3]).ravel() - load * self.load
            res = (1 - alpha) * res + alpha * re
            norm = np.linalg.norm(res) / self.norm
            if tangent:
                D = (1 - alpha) * D + alpha * plane.CE[:3]
        return norm, res, D, 0


if __name__ == "__main__":
    cli = argparse.ArgumentParser()
    cli.add_argument("prefix", type=Path)
    cli.add_argument("out", type=Path)
    cli.add_argument("keep", type=int)
    cli.add_argument("parts", type=int)
    cli.add_argument("steps", type=int)
    cli.add_argument("--budget", type=int, default=520)
    cli.add_argument("--mode", choices=("direct", "damped", "both"), default="direct")
    opt = cli.parse_args()
    with np.load(opt.prefix) as d:
        require(
            0 <= opt.keep <= len(d["u"]) and d.get("factor", 1.35) == 1.35, "bad prefix"
        )
        start = d["progress"][opt.keep - 1, 0] if opt.keep else 0.0
    require(not opt.out.exists() and 1 <= opt.steps <= 65536, "invalid output/steps")
    opt.limit = 36
    opt.factor = 1.35
    opt.midpoints = False
    opt.minimum = 65536
    opt.growth = 2.0
    if Partitioned(start, opt.parts).run(opt) != 1:
        raise SystemExit("incomplete partitioned path")
