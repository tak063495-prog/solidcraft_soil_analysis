"""Locate p21's paired rotation terms on the native accepted half-step material paths."""
import csv
import gzip
import json
from pathlib import Path
import sys

import numpy as np

from material import HERE, OUT, P18, P20, P21, check_endpoint, local, read, save

LEVELS = (256,512,1024)


def native(work,route,n,system,ref):
    folder = work/f"{route}-{n}"
    with (folder/"trace").open() as f:
        spans = {(r["from"],r["to"]) for line in f if line.startswith("{")
                 and (r:=json.loads(line)).get("stage")=="reload" and r.get("accepted")}
    points = {21:{},25:{}}
    records = []
    for row in map(json.loads,(folder/"samples.jsonl").read_text().splitlines()):
        a,m,b = row["span"]
        if (a,b) not in spans:
            continue
        records.append(row)
        for left,right,t0,t1 in (("left","mid",a,m),("mid","fine",m,b)):
            pp = row[left]["points"]
            ends = row[right]["points"]
            paths = local(work,system,pp,[s["jump_m"] for s in ends],history_bisection=True)
            for p,path,end in zip(points,paths,ends,strict=True):
                check_endpoint(end,path[-1])
                steps = len(path)-1
                for i,state in enumerate(path):
                    t = t0 + (t1-t0)*i/steps
                    if i == 0 and t in points[p]:
                        check_endpoint(state,points[p][t][0])
                        continue
                    points[p][t]=(state,[t0,t1],i,steps)
    for r in ref:
        for t in r["interval"]:
            assert t in points[r["point"]]
    return points,records,spans


def run(work):
    out = OUT/"c01/alternate"
    refs = read(P21/"c01/alternate/capacity-slip.json")
    levels = list(LEVELS)
    rows, contributions, summary = [], [], []
    accepted_nodes, archived_grids = [], []
    with gzip.open(out/"native-half-states.jsonl.gz","wt") as f:
        for route in ("outer","middle"):
            ref = [r for r in refs if r["route"]==route]
            samples = []
            for n in LEVELS:
                source = HERE.with_name("2026-11-28-remaining-p15" if route=="outer" else "2026-11-27-remaining-p14")
                system = read(source/f"c01/alternate/{route}/{n}/input.json")["joint_system"]
                pts,records,spans = native(work,route,n,system,ref)
                with np.load(P18/f"c01/alternate/{route}-reload.npz") as archive:
                    expected = archive[f"accepted_spans_{n}"]
                    assert spans=={(v[0],v[-1]) for v in expected}
                accepted_nodes.append({t for a,b in spans for t in (a,(a+b)/2,b)})
                samples.append(pts)
                for rec in records:
                    f.write(json.dumps(dict(route=route,level=n,**rec),separators=(",",":"))+"\n")
            with np.load(P18/f"c01/alternate/{route}-reload.npz") as archive:
                assert len(archive["progress"])==641
                archived_grids.append(set(archive["progress"]))
            gate = read(P20/"c01/alternate/gates.json")[route]
            assert (len(gate["fields"]),gate["passed_fields"],gate["common_coordinates"])==(22,17,1792)
            kt = system["joints"][0]["material"]["tangential_stiffness_kpa_m"]
            for r in ref:
                p = r["point"]
                a,b = r["interval"]
                maps = [v[p] for v in samples]
                times = sorted(t for t in set.intersection(*(set(v) for v in maps)) if a<=t<=b)
                assert times[0]==a and times[-1]==b and len(times)>2
                normal = np.array(maps[0][a][0]["normal"])
                tang = lambda v:v-(v@normal)[...,None]*normal
                tau = np.array(r["native_tangential_traction_kpa"])
                unit = tau/np.linalg.norm(tau,axis=-1)[...,None]
                v = unit.mean(1)
                def transverse(x):
                    return x-v*((x*v).sum(1)/(v*v).sum(1))[:,None]
                gap = -np.diff(tau,axis=0)
                sec = gap.sum(1)/np.linalg.norm(gap,axis=-1).sum(1)[:,None]
                weights = np.asarray(r["weight_by_pair"])
                # Linear functional taking the pair difference back to the measured field.
                pair_weight = weights*np.array([-1,1])
                coeff = np.array([pair_weight[0]*sec[0],
                                  pair_weight[1]*sec[1]-pair_weight[0]*sec[0],-pair_weight[1]*sec[1]])
                for l,mp in enumerate(maps):
                    endpoints = sorted(t for t in mp if a<=t<=b)
                    for left,right in zip(endpoints,endpoints[1:]):
                        old = mp[left][0]
                        state,half,sub,count = mp[right]
                        assert state["status"]==old["status"]=="slip"
                        # The same p21 projection at every material node gives an exact
                        # signed allocation per level, even at asynchronous material nodes.
                        def project(vec):
                            direction=v[l]
                            return vec-direction*((vec@direction)/(direction@direction))
                        ds=np.subtract(state["plastic_slip_m"],old["plastic_slip_m"])
                        dj=tang(np.subtract(state["jump_m"],old["jump_m"]))
                        da=state["accumulated_plastic_slip_m"]-old["accumulated_plastic_slip_m"]
                        assert da>0
                        direction=ds/da
                        old_tau=tang(np.asarray(old["traction_kpa"]))
                        new_tau=tang(np.asarray(state["traction_kpa"]))
                        angle=np.arctan2(normal@np.cross(old_tau,new_tau),old_tau@new_tau)
                        slip=-kt*(coeff[l]@project(ds))
                        jump=kt*(coeff[l]@project(dj))
                        rows.append(dict(route=route,field=r["field"],point=p,level=levels[l],
                            half_left=half[0],half_right=half[1],left=left,right=right,substep=sub,
                            partitions=count,state=state["status"],delta_accumulated_m=da,
                            flow_x=direction[0],flow_y=direction[1],flow_z=direction[2],
                            signed_traction_rotation_rad=angle,tangential_jump_dx_m=dj[0],
                            tangential_jump_dy_m=dj[1],tangential_jump_dz_m=dj[2],
                            slip=slip,jump=jump,net=slip+jump))
                sections=[]
                for left,right in zip(times,times[1:]):
                    def inc(k):
                        return np.array([np.subtract(mp[right][0][k],mp[left][0][k]) for mp in maps])
                    ds=inc("plastic_slip_m")
                    da=inc("accumulated_plastic_slip_m")
                    dj=tang(inc("jump_m"))
                    assert (da>0).all()
                    projected=transverse(ds/da[:,None])
                    # Symmetric flow / accumulated increment split on this time slice.
                    dir_pair=kt*(da[1:]+da[:-1])[:,None]/2*np.diff(projected,axis=0)
                    scalar_pair=kt*np.diff(da)[:,None]*(projected[1:]+projected[:-1])/2
                    jump_pair=-kt*np.diff(transverse(dj),axis=0)
                    terms={k:(sec*x).sum(1) for k,x in
                           (("flow",dir_pair),("scalar",scalar_pair),("jump",jump_pair))}
                    weighted={k:float(pair_weight@val) for k,val in terms.items()}
                    localrows=[s for s in rows if (s["route"],s["field"],s["point"])==(route,r["field"],p)
                               and left<=s["left"] and s["right"]<=right]
                    net_level=[sum(s["net"] for s in localrows if s["level"]==n) for n in LEVELS]
                    np.testing.assert_allclose(sum(net_level),sum(weighted.values()),
                                               atol=max(abs(weights))*5e-12)
                    entry=dict(route=route,point=p,field=r["field"],left=left,right=right,
                        weighted_flow=weighted["flow"],weighted_jump=weighted["jump"],
                        weighted_scalar=weighted["scalar"],net_rotation=weighted["flow"]+weighted["jump"],
                        signed_pair_net=(pair_weight*(terms["flow"]+terms["jump"])).tolist(),
                        net_fraction_of_absolute_terms=(weighted["flow"]+weighted["jump"])/
                            (abs(weighted["flow"])+abs(weighted["jump"])) if abs(weighted["flow"])+abs(weighted["jump"]) else 0.,
                        by_level_including_scalar=net_level,
                        **{k+"_pair_kpa":val.tolist() for k,val in terms.items()})
                    sections.append(entry)
                for key,parts in (("jump_rotation",["weighted_jump"]),
                                  ("slip_rotation",["weighted_flow","weighted_scalar"])):
                    np.testing.assert_allclose(sum(x[k] for x in sections for k in parts),
                        r["magnitude_contributions"][key],rtol=2e-7,atol=max(abs(weights))*1e-12)
                peak=max(sections,key=lambda x:x["net_rotation"])
                first=next((x for x in sections if x["net_rotation"]>0),None)
                summary.append(dict(route=route,point=p,field=r["field"],interval=[a,b],
                    common_material_intervals=len(sections),first_positive=first,maximum=peak,
                    opposite_sign_intervals=sum(x["weighted_flow"]*x["weighted_jump"]<0 for x in sections),
                    positive_intervals=sum(x["net_rotation"]>0 for x in sections),
                    sign_transitions=[x["left"] for i,x in enumerate(sections) if i>0
                                      and (x["net_rotation"]>0)!=(sections[i-1]["net_rotation"]>0)],
                    net=sum(x["net_rotation"] for x in sections),
                    by_level_with_scalar=np.sum([x["by_level_including_scalar"] for x in sections],axis=0).tolist()))
                contributions.extend(sections)
    shared = set.intersection(*accepted_nodes)
    assert len(shared)==641 and all(shared==g for g in archived_grids)
    with gzip.open(out/"native-rotation.csv.gz","wt") as f:
        w=csv.DictWriter(f,fieldnames=rows[0])
        w.writeheader()
        w.writerows(rows)
    save(out/"paired-material-intervals.json",contributions)
    save(out/"rotation-summary.json",summary)


if __name__=="__main__":
    run(Path(sys.argv[1]).resolve())
