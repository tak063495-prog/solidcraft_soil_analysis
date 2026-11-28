"""Trace the p20 length term to each level's Coulomb capacity and measured slip."""
import json
from pathlib import Path
import sys

import numpy as np

from point_slip import HERE, LEVELS, P20, states

P18=HERE.with_name("2026-11-28-remaining-p18")
P7=HERE.with_name("2026-11-26-remaining-p7")


def run(work,out):
    out.mkdir(exist_ok=True,parents=True)
    factors=json.loads((P20/"c01/alternate/factors.json").read_text())
    gates=json.loads((P20/"c01/alternate/gates.json").read_text())
    law=json.loads((P7/"c01/original256/input.json").read_text())["joint_system"]["joints"][0]["material"]
    mu,kt=law["friction_coefficient"],law["tangential_stiffness_kpa_m"]
    target={t for r in factors for t in r["interval"]}
    rows=[]
    all_ends=[]
    grids=[]
    for route in ("outer","middle"):
        assert (len(gates[route]["fields"]),gates[route]["passed_fields"],gates[route]["common_coordinates"])==(22,17,1792)
        levels=[]
        with np.load(P18/f"c01/alternate/{route}-reload.npz") as archive:
            common=archive["progress"]
            grids.append(common.copy())
            assert len(common)==641
            for n in LEVELS:
                ends,values=states(work/f"{route}-{n}",5,target)
                assert ends==set(archive[f"accepted_spans_{n}"][:,-1]) and target==set(values)
                spans=archive[f"accepted_spans_{n}"]
                all_ends.append(np.unique(spans))
                levels.append(values)
            for ref in (r for r in factors if r["route"]==route):
                t0,t1=ref["interval"]
                p=ref["point"]
                jj=np.searchsorted(common,[t0,t1])
                np.testing.assert_array_equal(common[jj],[t0,t1])
                nrm=archive["normals"][p]
                pts=[[v[t][p] for t in (t0,t1)] for v in levels]
                status=[[s[0] for s in pair] for pair in pts]
                assert all(s!="open" for pair in status for s in pair)
                slip,acc,q,jump=[np.array([[s[k] for s in pair] for pair in pts]) for k in (1,2,3,4)]
                def tang(v):
                    return v-(v@nrm)[...,None]*nrm
                tau=tang(q)
                cap=-mu*(q@nrm)
                amp=np.linalg.norm(tau,axis=-1)
                assert (cap>0).all() and (amp>0).all()
                unit=tau/amp[...,None]
                rho=amp/cap
                inc=lambda a:a[:,1]-a[:,0]
                avg=lambda a:(a[:,1]+a[:,0])/2
                da=inc(acc)
                ds=inc(slip)
                dj=tang(inc(jump))
                eff=np.divide(ds,da[:,None],out=np.zeros_like(ds),where=da[:,None]>0)
                assert (da>=0).all() and (np.linalg.norm(ds,axis=1)<=da+1e-14).all()
                np.testing.assert_allclose(inc(tau),kt*(dj-ds),rtol=5e-10,atol=2e-13)
                v=avg(unit)
                def transverse(x):
                    return x-v*((x*v).sum(-1)/(v*v).sum(-1))[:,None]
                terms=dict(capacity=v*(avg(rho)*inc(cap))[:,None],
                    mobilization=v*(avg(cap)*inc(rho))[:,None],
                    jump_rotation=kt*transverse(dj),slip_rotation=-kt*transverse(da[:,None]*eff))
                np.testing.assert_allclose(sum(terms.values()),inc(tau),rtol=5e-10,atol=2e-13)
                pairs=-np.diff(tau,axis=0)
                diff=archive["traction_difference"][:,jj,p]
                np.testing.assert_allclose(pairs,tang(diff),rtol=1e-10,atol=2e-14)
                mag=np.linalg.norm(pairs,axis=-1)
                np.testing.assert_allclose(mag,ref["length_by_level_pair"],rtol=1e-10,atol=2e-14)
                # Exact secant of the Euclidean norm, with both positive endpoint lengths.
                sec=pairs.sum(1)/mag.sum(1)[:,None]
                dm={k:(sec*(-np.diff(v,axis=0))).sum(-1) for k,v in terms.items()}
                # Distinguish a difference in accumulated increment from a change of its
                # effective direction. With g = Q e, use the symmetric product difference
                # between neighboring discretizations, never divide by a level-pair gap.
                g=transverse(eff)
                g_mean=(g[:-1]+g[1:])/2
                da_mean=(da[:-1]+da[1:])/2
                slip_scalar=kt*np.diff(da)[:,None]*g_mean
                slip_flow=kt*da_mean[:,None]*np.diff(g,axis=0)
                scalar_term=(sec*slip_scalar).sum(-1)
                flow_term=(sec*slip_flow).sum(-1)
                np.testing.assert_allclose(scalar_term+flow_term,dm["slip_rotation"],rtol=1e-7,atol=5e-14)
                np.testing.assert_allclose(sum(dm.values()),inc(mag),rtol=1e-6,atol=5e-13)
                f=np.array(ref["projected_field"]).mean(1)
                u=np.array(ref["direction_by_level_pair"]).mean(1)
                weight=(f*u).sum(1)
                attribution={k:float(np.diff(weight*val)[0]) for k,val in dm.items()}
                scale=np.linalg.norm(weight,1)
                np.testing.assert_allclose(sum(attribution.values()),ref["contributions"]["magnitude"],
                                           rtol=1e-7,atol=scale*5e-13)
                # Counterfactual lengths at the same point. Preserve the measured
                # fine/coarse field weights and change capacity or unit traction direction.
                def swapped_length(i,j):
                    tr=(cap[:,i]*rho[:,i])[:,None]*unit[:,j]
                    return np.linalg.norm(-np.diff(tr,axis=0),axis=-1)
                m0=swapped_length(0,0)
                swaps={f"{i}{j}":float(np.diff(weight*(swapped_length(i,j)-m0))[0])
                       for i in range(2) for j in range(2)}
                np.testing.assert_allclose(swaps["11"],ref["contributions"]["magnitude"],
                                           rtol=1e-7,atol=scale*5e-13)
                rows.append(dict(route=route,point=p,field=ref["field"],interval=[t0,t1],levels=LEVELS,
                    amplitude_direction_swaps=swaps,status=status,capacity_kpa=cap.tolist(),capacity_change_kpa=inc(cap).tolist(),
                    mobilized_fraction=rho.tolist(),accumulated_m=acc.tolist(),accumulated_change_m=da.tolist(),
                    plastic_slip_change_m=ds.tolist(),tangential_jump_change_m=dj.tolist(),
                    effective_slip_direction=eff.tolist(),native_tangential_traction_kpa=tau.tolist(),
                    pair_length_kpa=mag.tolist(),pair_length_change_kpa=inc(mag).tolist(),
                    length_change_terms_kpa={k:v.tolist() for k,v in dm.items()},
                    weight_by_pair=weight.tolist(),magnitude_contributions=attribution,
                    slip_rotation_split=dict(pair_accumulated_increment_kpa=scalar_term.tolist(),
                        pair_projected_direction_kpa=flow_term.tolist(),
                        magnitude_from_accumulated_increment=float(np.diff(weight*scalar_term)[0]),
                        magnitude_from_projected_direction=float(np.diff(weight*flow_term)[0])) ,
                    remaining_without_term={k:float(sum(value for other,value in attribution.items() if other!=k))
                                            for k in attribution},
                    measured_magnitude_contribution=ref["contributions"]["magnitude"]))
    shared=all_ends[0]
    for arr in all_ends[1:]:
        shared=np.intersect1d(shared,arr)
    for archived in grids:
        np.testing.assert_array_equal(shared,archived)
    assert len(rows)==8
    (out/"capacity-slip.json").write_text(json.dumps(rows,indent=2,allow_nan=False)+"\n")


if __name__=="__main__":
    run(Path(sys.argv[1]),Path(sys.argv[2]))
