"""Observe the p21 minus-833 history operator separately on its two tangential inputs."""
import importlib.util
import inspect
from pathlib import Path
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
spec = importlib.util.spec_from_file_location("p21_face",HERE.with_name("2026-11-29-remaining-p21")/"face.py")
face = importlib.util.module_from_spec(spec)
spec.loader.exec_module(face)

# Insert readers into the p21 generator after it has installed its original guards.
# The primary integrals and the propagated radii are unchanged.
def observe(sign, out, mode):
    source = inspect.getsource(face.install_and_run)
    anchor = '    env = dict(vars(p16)'
    pos = source.index(anchor)
    source = source[:pos] + '''    source = augment(source)
''' + source[pos:]
    scope = dict(vars(face), augment=augment)
    exec(compile(source, __file__, "exec"), scope)
    scope["install_and_run"](sign, out, mode, True, True, False, False)


def augment(source):
    change = face.p20.changed
    source = change(source, "    along = 0.", """    along = 0.
    split = np.zeros((2,3))
    opposite = 0.
    split_action = np.zeros((2,len(A)))
    split_component = np.zeros((2,len(A)))""")
    source = change(source, "            tiles += len(cells)", """            if step == 833:
                rev = support(-za,-zb,lo,hi,mid,rad).max(1)
                opposite += size*(np.minimum(rev, np.minimum(
                    (np.hypot(za,zb)*rad[:,None]).max(1),
                    (abs(za)*width[:,0,None]+abs(zb)*width[:,1,None]).max(1)))+amp_guard*rad).sum()
                for d,col in enumerate((a,b)):
                    # The projected feasible set along a single input axis lies
                    # in its signed box and the original distance disk.
                    extent = np.minimum(rad, width[:,d])
                    coeff = (za,zb)[d]
                    op = np.sqrt((col*col).sum(2)).max(1)
                    single = lambda sg: np.minimum(
                        (abs(coeff)*extent[:,None]).max(1),
                        support(sg*coeff if d==0 else np.zeros_like(coeff),
                                sg*coeff if d==1 else np.zeros_like(coeff),
                                lo,hi,mid,rad).max(1))
                    guard = amp_guard*rad
                    split[d] += size*np.array([((1+1e-12)*op*extent+guard).sum(),
                                               (single(1)+guard).sum(),(single(-1)+guard).sum()])
                    split_component[d] += size*((abs(col).max(1)*extent[:,None]).sum(0)+guard.sum())
                    ff = np.zeros_like(midpoint_force)
                    for nodes,side in zip(ids,(-1,1),strict=True):
                        ff[nodes,d] += side*m[:,d]
                    split_action[d] += A@ff.ravel()[red.free]
            tiles += len(cells)""")
    return change(source, "    return action,", """    if step == 833:
        np.savez_compressed(dest.with_name("axis-support.npz"), axes=split, mid=split_action,
            component=split_component, opposite=opposite, direction=direction)
    return action,""")


if __name__ == "__main__":
    dest = Path(sys.argv[1])
    dest.mkdir(parents=True,exist_ok=True)
    face.p16.run = observe
    face.p20.run("minus",dest)
