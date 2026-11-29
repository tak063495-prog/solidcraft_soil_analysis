"""Reintegrate ranked nominal leaves and independently bound the tangent on the ball."""
from destination import OUT
import csv
import gzip
import math
import argparse

import numpy as np

from face_data import HERE, chain, image, load, loc, save


def nominal(grid, weights, areas, jumps, ctx, amps, basis):
    n = len(grid)
    cells = (grid[None] @ weights[:,None]).reshape(-1,15,15)
    areas = np.repeat(areas/n,n)
    h = np.zeros((len(cells),2))
    enc = h.copy(),h.copy()
    for jump,u in zip(jumps,ctx.u,strict=True):
        coeff = cells@jump
        point = basis@coeff
        trial = ctx.kt*point[:,:2]+h
        radius = -ctx.mu*ctx.kn*point[:,2]
        pad = 1e-11*abs(u).max()+1e-90
        assert (coeff[:,:,2].max(1)+pad<0).all()
        h -= trial*np.maximum(0,1-radius/np.maximum(np.linalg.norm(trial,axis=1),1e-90))[:,None]
        enc,_ = chain.project((coeff.min(1)-pad,coeff.max(1)+pad),enc,ctx.kt,ctx.mu*ctx.kn)
    width = np.maximum(abs(h-enc[0]),abs(enc[1]-h))*(1+1e-12)+1e-85
    err = areas*np.repeat(amps,n)*np.linalg.norm(width,axis=1)
    return err.reshape(-1,n).sum(1),cells.mean(1).T@(areas[:,None]*h)


def run(children):
    ctx = load("plus",834)
    old = ctx.row["nodal_center"]
    base = ctx.row["center_only_inverse_test"]
    full = ctx.row["inverse_test"]
    mats = loc.subdivision()
    g16 = (mats[:,None]@mats[None]).reshape(-1,15,15)
    g64 = (mats[:,None]@g16[None]).reshape(-1,15,15)
    g256 = (mats[:,None]@g64[None]).reshape(-1,15,15)
    target_grid = g256 if children == 256 else (mats[:,None]@g256[None]).reshape(-1,15,15)
    coeffs = chain.face.base.prev.ALPHA
    basis = np.array([math.factorial(4)/math.prod(math.factorial(int(i)) for i in a)/3**4 for a in coeffs])
    archive = ctx.leaves
    keys = archive["block_leaf"][archive["selected_indices"]]
    source = archive["child_tile_remainder_m"].sum(1)
    assert archive["child_tile_remainder_m"].shape[1]==64
    order = np.argsort(-source,kind="stable")
    n = int(np.searchsorted(np.cumsum(source[order]),0.75*sum(source))+1)
    chosen = order[:n]
    force = ctx.direct["center_kn"].copy()
    elastic = np.ones(len(ctx.parent),bool)
    elastic[ctx.selected] = ctx.hist["leaf_stick"]
    past = ctx.expand("past_enclosed_kpa")
    before,after,stuck,cells_total = 0.,0.,0,0
    changes = []
    tanrows = []
    for block,(mesh,red_block) in enumerate(zip(ctx.mesh,ctx.red.blocks,strict=True)):
        sl,_,ids,*_ = red_block
        _,W,_,orient,area,gain2 = mesh
        W = W.reshape(-1,15,15)
        jumps = [(u.reshape(-1,3)[ids[1]]-u.reshape(-1,3)[ids[0]])*[1,1,orient] for u in ctx.u]
        V = [(ctx.A[:,ctx.ix[3*ids[1]+d]]-ctx.A[:,ctx.ix[3*ids[0]+d]]).T for d in (0,1)]
        normA = old["reference_inverse_frobenius_upper_m_kn"]
        for j in range(0, len(sel:=chosen[keys[chosen,0]==block]),8):
            pos = sel[j:j+8]
            k = keys[pos,1]
            amp = np.sqrt(sum(np.sum((W[k]@v)**2,axis=2) for v in V).max(1))+1e-10*normA*np.sqrt(gain2[k])
            b,f0 = nominal(g64,W[k],area[k],jumps,ctx,amp,basis)
            a,f1 = nominal(target_grid,W[k],area[k],jumps,ctx,amp,basis)
            np.testing.assert_allclose(b,source[pos],rtol=1e-12,atol=1e-35)
            changes.extend(zip([block]*len(k),k,b,a,strict=True))
            for nodes,side in zip(ids,(-1,1),strict=True):
                force[nodes,:2] += side*(f1-f0)
        uncertain = np.flatnonzero(~elastic[sl])
        for j in range(0,len(uncertain),8):
            k = uncertain[j:j+8]
            right = np.sqrt(gain2[k])
            left = np.sqrt(sum(((W[k]@v)**2).sum(2) for v in V).max(1))+1e-10*normA*right
            factor = np.hypot(ctx.kt,ctx.mu*ctx.kn)
            orig = area[k]*left*right*factor
            cells = (g16[None]@W[k,None]).reshape(-1,15,15)
            right_new = np.sqrt(2*(cells*cells).sum(2).max(1))*(1+1e-12)+1e-12*np.repeat(right,16)
            z = cells@jumps[-1]
            pad = 1e-11*np.max(abs(ctx.u[-1]))+1e-90
            ball = chain.face.expand((z.min(1)-pad,z.max(1)+pad),right_new*1e-8)
            hh = tuple(np.repeat(h[sl][k],16,axis=0) for h in past)
            _,stick = chain.project(ball,hh,ctx.kt,ctx.mu*ctx.kn)
            a,b = [cells@v for v in V]
            aa,bb,ab = (a*a).sum(2),(b*b).sum(2),(a*b).sum(2)
            left_new = np.sqrt(.5*(aa+bb+np.hypot(aa-bb,2*ab))).max(1)*(1+1e-12)+1e-10*normA*right_new
            term = (left_new*right_new*(~stick)).reshape(-1,16).mean(1)*area[k]*factor
            new = np.minimum(term,orig)
            before += orig.sum()
            after += new.sum()
            stuck += int(stick.sum())
            cells_total += len(stick)
            tanrows.extend(zip([block]*len(k),k,orig,new,stick.reshape(-1,16).sum(1),strict=True))
    for name,header,records in [
        ("nominal",["block","leaf","before_m","after_m"],changes),
        ("tangent",["block","leaf","before","after","elastic_children"],tanrows)]:
        filename = f"plus-834-{children}-nominal.csv.gz" if name=="nominal" else "plus-834-tangent.csv.gz"
        with gzip.open(OUT/"c02"/filename,"wt") as f:
            w = csv.writer(f)
            w.writerow(header)
            w.writerows(records)
    np.testing.assert_allclose(before*(1+1e-9),old["projected_tangent_defect"],rtol=1e-12)
    q = old["elastic_inverse_defect"]+after*(1+1e-9)
    err = (ctx.direct["direct_error_m"]+math.fsum(a-b for _,_,b,a in changes))*(1+1e-12)
    fv = force.ravel()[ctx.red.free]
    prior_f = ctx.direct["center_kn"].ravel()[ctx.red.free]
    # Upper-bound the updated rounding term without recovering a guard by subtraction.
    guard_delta = normA*1e-12*np.linalg.norm(fv-prior_f)
    guard = base["force_guard_m"]+guard_delta
    c = ctx.A@fv
    act = np.linalg.norm(c)*(1+1e-9)
    nominal_nm = (act+err*(1+1e-9)+guard)*1e9
    only_tangent = base["ball_image_upper_m"]*1e9 + 10*(q-base["contraction_upper"])
    old_c = ctx.direct["center_after_inverse_m"]
    pp = ctx.pair
    # Retain the old direction only with an explicit triangle bound on the center change.
    projected = image(old_c,pp["mid_action_m"],pp["remainder_m"],pp["component_radius_m"],
                      pp["center_direction_support_m"])+np.linalg.norm(c-old_c)
    scalar = np.linalg.norm(c+pp["mid_action_m"])+pp["remainder_m"]
    history_nm = ((min(scalar,projected)+err)*(1+1e-9)+full["force_guard_m"]+guard_delta)*1e9+10*q
    save(f"plus-834-{children}.json",dict(children=children,selected=n,active=len(keys),tangent_leaves=len(tanrows),subcells=cells_total,
         newly_proven_elastic_subcells=stuck,previous_radius_nm=1e9*ctx.row["previous_radius_m"],
         center_action_nm=act*1e9,roundoff_nm=guard*1e9,nominal_remainder_nm=err*(1+1e-9)*1e9,
         old_contraction=base["contraction_upper"],new_contraction=q,base_inverse_defect=old["elastic_inverse_defect"],
         center_before_nm=base["ball_image_upper_m"]*1e9,nominal_only_image_nm=nominal_nm+10*base["contraction_upper"],
         tangent_only_image_nm=only_tangent,combined_center_nm=nominal_nm+10*q,history_image_nm=history_nm,
         diagnostic_inclusion=bool(history_nm<10),full_history_relative_upper=None))


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("children",type=int,choices=(256,1024))
    run(parser.parse_args().children)
