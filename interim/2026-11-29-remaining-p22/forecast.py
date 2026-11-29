"""Post-trial attribution against fixed p21 forecasts. No equilibrium solve in this analysis."""
import csv
import gzip
import json
from pathlib import Path
import sys

import numpy as np

from material import OUT, P21, P7, check_endpoint, local, read, save


def run(work):
    out = OUT/"c01/original"
    observed = [json.loads(s) for s in (work/"original-1024/samples.jsonl").read_text().splitlines()]
    with gzip.open(P21/"c01/original/pretrial.jsonl.gz","rt") as f:
        forecasts = {r["attempt"]:r for r in map(json.loads,f)}
    system = read(P7/"c01/original1024/input.json")["joint_system"]
    scores = {r["attempt"]:r for r in read(P21/"c01/original/forecast-score.json")["trials"]}
    detail, summary, snapshots, substeps = [], [], [], []
    with np.load(P21/"c01/original/predicted-displacements.npz") as pred:
        for n in (626,627,628,629,630,632):
            r = forecasts[n]
            s = scores[n]
            a,b = r["from"],r["to"]
            m = (a+b)/2
            row, = [v for v in observed if v["span"]==[a,m,b]]
            snapshots.append(dict(attempt=n,**row))
            u = {k:np.array(row[k]["u"]) for k in ("left","mid","coarse","fine")}
            np.testing.assert_array_equal(u["left"],r["u_parent"])
            pm,pe = pred["u_m"][np.flatnonzero(pred["attempt"]==n).item()]
            u_res = dict(mid=u["mid"]-pm, fine=u["fine"]-pe,coarse=u["coarse"]-pe,
                         second_increment=(u["fine"]-u["mid"])-(pe-pm))
            points = row["left"]["points"]
            rate = np.asarray(r["jump_rate_m"])
            starts = np.array([p["jump_m"] for p in points])
            dp = rate*(b-a)
            pred_mid, pred_end = starts+0.5*dp, starts+dp
            actual = {k:np.array([p["jump_m"] for p in row[k]["points"]]) for k in ("mid","fine","coarse")}
            ph = local(work,system,points,pred_mid)
            mh4 = local(work,system,points,actual["mid"])
            ah = local(work,system,points,actual["mid"],history_bisection=True)
            ph8 = local(work,system,points,pred_mid,history_bisection=True)
            pc = local(work,system,points,pred_end)
            mc4 = local(work,system,points,actual["coarse"])
            ac = local(work,system,points,actual["coarse"],history_bisection=True)
            pc8 = local(work,system,points,pred_end,history_bisection=True)
            def finish(half,target,native=False):
                return local(work,system,[path[-1] for path in half],target,history_bisection=native)
            pf,af = finish(ph,pred_end),finish(ah,actual["fine"],True)
            pf8 = finish(ph8,pred_end,True)
            mf4 = finish(mh4,actual["fine"])
            # Change only the midpoint path or only the coarse/fine equilibrium endpoints.
            mid_only,end_only = finish(mh4,pred_end),finish(ph,actual["fine"])
            for k,paths in (("mid",ah),("coarse",ac),("fine",af)):
                for state,path in zip(row[k]["points"],paths,strict=True):
                    check_endpoint(state,path[-1])
            def slip(paths):
                return np.array([v[-1]["plastic_slip_m"] for v in paths])
            errors = [slip(pc)-slip(pf),slip(pc)-slip(mid_only),
                      slip(mc4)-slip(end_only),slip(ac)-slip(af),slip(mc4)-slip(mf4),slip(pc8)-slip(pf8)]
            budget = r["budget_m"]
            ratios = [np.abs(e).max(1)/budget for e in errors]
            np.testing.assert_array_equal(errors[0],r["error_m"])
            for i,k in ((0,"tangent_ratio"),(3,"actual_ratio")):
                np.testing.assert_array_equal(ratios[i],s[k])
            def statuses(paths,p):
                return "/".join(v["status"] for v in paths[p][1:])
            for p in range(len(points)):
                jm = actual["mid"][p]-pred_mid[p]
                je = actual["fine"][p]-pred_end[p]
                entry = dict(attempt=n,point=p,left=a,mid=m,right=b,accepted=s["accepted"],
                    parent_branch=points[p]["status"],pred_mid=statuses(ph,p),actual_mid=statuses(ah,p),
                    pred_second=statuses(pf,p),actual_second=statuses(af,p),
                    pred_coarse=statuses(pc,p),actual_coarse=statuses(ac,p),
                    mid_jump_residual_nm=np.linalg.norm(jm)*1e9,
                    fine_jump_residual_nm=np.linalg.norm(je)*1e9,
                    second_increment_residual_nm=np.linalg.norm(je-jm)*1e9,
                    coarse_jump_residual_nm=np.linalg.norm(actual["coarse"][p]-pred_end[p])*1e9,
                    predicted_ratio=ratios[0][p],measured_mid_only_ratio=ratios[1][p],
                    measured_end_only_ratio=ratios[2][p],actual_ratio=ratios[3][p],
                    measured_geometry_forecast_partition_ratio=ratios[4][p],
                    predicted_geometry_native_partition_ratio=ratios[5][p],
                    predicted_half_count=len(ph[p])-1,actual_half_count=len(ah[p])-1)
                for segment,predicted,matched,measured,left,right in (
                    ("first",ph,ph8,ah,a,m),("second",pf,pf8,af,m,b),("coarse",pc,pc8,ac,a,b)
                ):
                    # Internal nodes are local constitutive samples along each
                    # endpoint jump segment. No interior equilibrium is assumed.
                    pp,matched_path,ap = predicted[p],matched[p],measured[p]
                    assert len(matched_path)==len(ap)
                    # Compare the four-node predictor only where it has a node.
                    for j,(ps,act) in enumerate(zip(matched_path[1:],ap[1:],strict=True),1):
                        numerator = j*(len(pp)-1)
                        index,rem = divmod(numerator,len(ap)-1)
                        prebranch = pp[index]["status"] if rem == 0 else None
                        dx = np.subtract(act["jump_m"],ps["jump_m"])*1e9
                        ds = np.subtract(act["plastic_slip_m"],ps["plastic_slip_m"])*1e9
                        substeps.append(dict(attempt=n,point=p,segment=segment,substep=j,
                            partitions=len(ap)-1,progress=left+(right-left)*j/(len(ap)-1),
                            predicted=prebranch,predicted_geometry_native_partition=ps["status"],
                            measured=act["status"],
                            jump_dx_nm=dx[0],jump_dy_nm=dx[1],jump_dz_nm=dx[2],
                            slip_dx_nm=ds[0],slip_dy_nm=ds[1],slip_dz_nm=ds[2]))
                detail.append(entry)
            summary.append(dict(attempt=n,span=[a,m,b],accepted=s["accepted"],
                predicted=s["tangent_points"],actual=s["actual_points"],
                predicted_geometry_native_partition_points=np.flatnonzero(ratios[5]>1).tolist(),
                measured_geometry_forecast_partition_points=np.flatnonzero(ratios[4]>1).tolist(),
                node_max_displacement_residual_indices={k:int(np.linalg.norm(v,axis=-1).argmax()) for k,v in u_res.items()},
                node_max_displacement_residual_nm={k:float(np.linalg.norm(v,axis=-1).max()*1e9)
                                                  for k,v in u_res.items()},
                branch_discrepancies=[dict(point=e["point"],segment=e["segment"],substep=e["substep"],
                    progress=e["progress"],predicted=e["predicted"],measured=e["measured"]) for e in substeps
                    if e["attempt"]==n and e["predicted"] is not None and e["predicted"]!=e["measured"]],
                points=[e for e in detail if e["attempt"]==n and e["point"] in
                        set(s["tangent_points"]+s["actual_points"]+[28,30,31])]))
    with gzip.open(out/"measured-states.jsonl.gz","wt") as f:
        for row in snapshots:
            f.write(json.dumps(row,separators=(",",":"))+"\n")
    with gzip.open(out/"forecast-residuals.csv.gz","wt") as f:
        w=csv.DictWriter(f,fieldnames=detail[0])
        w.writeheader()
        w.writerows(detail)
    with gzip.open(out/"material-branch-residuals.csv.gz","wt") as stream:
        writer = csv.DictWriter(stream,fieldnames=substeps[0])
        writer.writeheader()
        writer.writerows(substeps)
    save(out/"residual-summary.json",summary)


if __name__=="__main__":
    run(Path(sys.argv[1]).resolve())
