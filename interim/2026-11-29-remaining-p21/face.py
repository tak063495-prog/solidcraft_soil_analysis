"""Factorial comparison against the p20 face proof on the same nominal quadrature."""
import argparse
import csv
import gzip
import inspect
from pathlib import Path
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.with_name("2026-11-28-remaining-p20")))
import face_refine as p20

p18 = p20.previous
p16 = p18.p16
base_paired = p16.paired
base_run = p16.run


def support(a, b, lo, hi, mid, radius):
    """Upper support of the signed box relative to mid, intersected with its disk.

    Reflection into the first quadrant and allowing zero as a lower coordinate
    can only enlarge the feasible set. If the disk extremum violates a side,
    the extremum on that side is bounded by the circle and the other side.
    """
    x, y = abs(a), abs(b)
    bx = np.maximum(0., np.where(a >= 0, (hi-mid)[:, 0, None], (mid-lo)[:, 0, None]))
    by = np.maximum(0., np.where(b >= 0, (hi-mid)[:, 1, None], (mid-lo)[:, 1, None]))
    norm = np.hypot(x, y)
    r = radius[:, None]
    value = np.minimum(norm*r, x*bx+y*by)
    for c, d, limit in ((x, y, bx), (y, x, by)):
        # The small absolute support padding also covers the circle/side junction.
        clipped = limit*c + d*np.sqrt(np.maximum(0., (r-limit)*(r+limit)))
        value = np.where(c*r > limit*norm, np.minimum(value, clipped), value)
    return value + 1e-10*norm*r + 1e-80


def install_and_run(sign, out, mode, radius, directions, tighter_833, audit_834):
    nominal = p18.p15.integrate  # installed by p20, includes its exact 833 cohorts
    source = inspect.getsource(p18.integrate)
    source = p20.changed(source, 'if int(step) < {"plus":833, "minus":832}[sign]:',
                         'if int(step) < 832:')
    source = p20.changed(source, 'cohort = min({"minus":negative_group,"plus":4230}[sign],len(keys))',
                         'cohort = len(keys)')
    scope = vars(p18).copy()
    exec(compile(source, __file__, "exec"), scope)
    fine_parent = source.replace("    basis =", "    finer = (mats[:,None] @ finer[None]).reshape(-1,15,15)\n    basis =")
    fine_scope = vars(p18).copy()
    exec(compile(fine_parent, __file__, "exec"), fine_scope)
    def integrate(*args):
        step = int(args[-1].stem.split("-")[1])
        if step == 833 and tighter_833:
            return fine_scope["integrate"](*args)
        if (step == 832 and radius) or step > 833:
            return scope["integrate"](*args)
        return nominal(*args)
    p18.p15.integrate = integrate

    with gzip.open(p20.P19/f"c02/baseline/{sign}-833-by-leaf.csv.gz", "rt") as stream:
        chosen = {(int(r["block"]), int(r["leaf"])) for r in csv.DictReader(stream)
                  if (r["refined"] == "True") == (sign == "plus")}
    source = inspect.getsource(base_paired)
    change = p20.changed
    source = change(source, "    norm_a =", '''    step = int(dest.stem.split("-")[1])
    if sign_name == "plus" and step >= 833:
        restrict = (mats[:, None] @ restrict[None]).reshape(-1, 15, 15)
    finer = (mats[:, None] @ restrict[None]).reshape(-1, 15, 15)
    norm_a =''')
    source = change(source, "for block, mesh in zip(red.blocks, refined, strict=True):",
                    "for block_id,(block,mesh) in enumerate(zip(red.blocks,refined,strict=True)):")
    source = change(source, "cells = restrict @ weights[k]",
                    "cells = (finer if step > 833 or step == 833 and (block_id,k) in chosen else restrict) @ weights[k]")
    source = change(source, "            remainder += ", '''            if step >= 833 and directions:
                # Spectral norm is the largest support over unit output directions.
                # Convexity bounds every interior Bernstein combination by its
                # largest coefficient norm. Scale before adding the original guard.
                aa, bb, ab = (a*a).sum(2), (b*b).sum(2), (a*b).sum(2)
                op = np.sqrt(0.5*(aa+bb+np.hypot(aa-bb,2*ab))).max(1)
                amps = np.minimum(amps, op*(1+1e-12)+amp_guard)
            remainder += ''')
    source = change(source, "            along +=", '''            if step >= 833 and directions:
                directional = np.minimum(directional, support(za,zb,lo,hi,mid,rad).max(1))
            along +=''')
    if audit_834:
        source = change(source, "    along = 0.", "    along = 0.\n    old_along = old_rem = 0.")
        source = change(source, "                # Spectral norm", "                old_rem += size*(amps @ rad)\n                # Spectral norm")
        source = change(source, "                directional = np.minimum(directional, support", "                old_along += size*(directional+amp_guard*rad).sum()\n                directional = np.minimum(directional, support")
        source = change(source, "    return action,", """    if step >= 834:
        np.savez_compressed(dest.with_name(dest.stem+"-original-support.npz"),
                            along=old_along, rem=old_rem, direction=direction)
    return action,""")
    env = dict(vars(p16), chosen=chosen, directions=directions, sign_name=sign, support=support)
    exec(compile(source, __file__, "exec"), env)
    p16.paired = env["paired"]
    base_run(sign, out, mode)


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("sign", choices=["minus", "plus"])
    parser.add_argument("out", type=Path)
    parser.add_argument("--radius", action="store_true")
    parser.add_argument("--directions", action="store_true")
    parser.add_argument("--tighter-833", action="store_true")
    parser.add_argument("--audit-834", action="store_true")
    args = parser.parse_args()
    args.out.mkdir(parents=True, exist_ok=True)
    p16.run = lambda s,o,m: install_and_run(s,o,m,args.radius,args.directions,args.tighter_833,args.audit_834)
    p20.run(args.sign, args.out)
