"""Jointly enclose both tangential components at the same material position."""
from destination import OUT
import csv
import gzip
import inspect
from pathlib import Path
import sys

import numpy as np

from face_data import HERE, image, load, proof, save


def paired(red,mesh,us,radii,box,kt,km,A,ix,direction,dest,chosen):
    p16 = proof.p16
    change = proof.p20.changed
    src = inspect.getsource(proof.base_paired)
    ranks = []
    with gzip.open(proof.p20.P19/"c02/baseline/minus-833-by-leaf.csv.gz","rt") as f:
        finer = {(int(r["block"]),int(r["leaf"])) for r in csv.DictReader(f) if r["refined"]=="False"}
    src = change(src,"    norm_a =", """    grid64 = (mats[:,None] @ restrict[None]).reshape(-1,15,15)
    grid256 = (mats[:,None] @ grid64[None]).reshape(-1,15,15)
    norm_a =""")
    src = change(src,"for block, mesh in zip(red.blocks, refined, strict=True):",
                 "for block_id,(block, mesh) in enumerate(zip(red.blocks, refined, strict=True)):")
    src = change(src,"cells = restrict @ weights[k]", """key = (block_id,k)
            selected = key in chosen
            base = grid64 if key in finer else restrict
            grid = (grid256 if key in finer else grid64) if selected else base
            cells = grid @ weights[k]""")
    # The three jump rows are orthogonal and have the same shape gain.
    # The tangential and normal changes share a single Euclidean uncertainty ball.
    src = change(src,"uncertainty = gain*radius", """cell_gain = (np.sqrt(2*(cells*cells).sum(2).max(1))*(1+1e-12)
                             + 1e-12*gain) if selected else gain
                uncertainty = cell_gain*radius""")
    src = change(src,"box[0]-uncertainty, box[1]+uncertainty",
                 "box[0]-np.asarray(uncertainty).reshape(-1,1), box[1]+np.asarray(uncertainty).reshape(-1,1)")
    src = change(src,"(kt+km)*uncertainty",
                 "(np.hypot(kt,km)*(1+1e-12) if selected else kt+km)*uncertainty")
    src = change(src,"            remainder +=", """            aa, bb, ab = (a*a).sum(2), (b*b).sum(2), (a*b).sum(2)
            op = np.sqrt(0.5*(aa+bb+np.hypot(aa-bb,2*ab))).max(1)
            amps = np.minimum(amps, op*(1+1e-12)+amp_guard)
            remainder +=""")
    src = change(src,"            along +=", """            directional = np.minimum(directional,support(za,zb,lo,hi,mid,rad).max(1))
            x = np.minimum((abs(za)*np.minimum(rad,width[:,0])[:,None]).max(1),
                           support(za,np.zeros_like(zb),lo,hi,mid,rad).max(1))
            ranks.append((block_id,int(k),size*(x+amp_guard*rad).sum(),
                          size*(directional+amp_guard*rad).sum(),size*(amps@rad)))
            along +=""")
    scope = dict(vars(p16),ranks=ranks,chosen=chosen,finer=finer,support=proof.support)
    exec(compile(src,__file__,"exec"), scope)
    result = scope["paired"](red,mesh,us,radii,box,kt,km,A,ix,direction,dest)
    return ranks, result


def integrate(data, chosen, dest):
    center = data.direct["center_after_inverse_m"]
    return paired(data.red,data.mesh,data.u,data.radii,data.expand("paired_at_center_kpa"),
                  data.kt,data.mu*data.kn,data.A,data.ix,center/np.linalg.norm(center),dest,chosen)


def run(work):
    data = load("minus",833)
    rows, old = integrate(data,set(),work/"before.npz")
    rank = sorted(rows,key=lambda r:-r[2])
    xs = np.cumsum([r[2] for r in rank])
    # Smallest leading cohort covering one half of p22's x support.
    n = np.searchsorted(xs,0.5*xs[-1])+1
    chosen = {tuple(r[:2]) for r in rank[:n]}
    updated, new = integrate(data,chosen,OUT/"c02/minus-833-paired.npz")
    table = {tuple(r[:2]):r for r in updated}
    with gzip.open(OUT/"c02/minus-833-leaves.csv.gz","wt") as f:
        w = csv.writer(f)
        w.writerow(["block","leaf","selected","x_before_m","xy_before_m","norm_before_m",
                    "x_after_m","xy_after_m","norm_after_m"])
        for block,k,*v in rank:
            w.writerow([block,k,(block,k) in chosen,*v,*table[block,k][2:]])
    ct, full = data.row["center_only_inverse_test"], data.row["inverse_test"]
    constant = ct["direct_center_remainder_m"]+full["force_guard_m"]+1e-8*full["contraction_upper"]
    def summarize(r):
        action,_,rem,component,along,count = r
        val = image(data.direct["center_after_inverse_m"],action,rem,component,along)
        return dict(image_nm=1e9*(constant+(1+1e-9)*val),directional_nm=1e9*along,
                    norm_bound_nm=1e9*rem,tiles=count)
    a,b = summarize(old),summarize(new)
    np.testing.assert_allclose(a["image_nm"],1e9*full["ball_image_upper_m"],rtol=1e-11)
    np.testing.assert_allclose(xs[-1]*1e9,1.174626,atol=5e-7,rtol=0)
    save("minus-833.json",dict(before=a,after=b,change_nm=b["image_nm"]-a["image_nm"],
         excess_nm=b["image_nm"]-10,selected=len(chosen),active=len(rank),
         selected_x_nm=xs[n-1]*1e9,total_x_nm=xs[-1]*1e9,
         previous_radius_nm=1e9*data.row["previous_radius_m"],
         diagnostic_inclusion=bool(b["image_nm"]<10),full_history_relative_upper=None))


if __name__ == "__main__":
    run(Path(sys.argv[1]))
