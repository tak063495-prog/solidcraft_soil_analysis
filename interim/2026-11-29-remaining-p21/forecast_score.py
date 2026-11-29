"""Score live equilibrium-tangent forecasts against the independently saved p20 verdicts."""
import gzip
import json
from pathlib import Path
import shutil
import sys

import numpy as np

HERE=Path(__file__).resolve().parent
P20=HERE.with_name("2026-11-28-remaining-p20")


def run(work,out):
    out.mkdir(exist_ok=True,parents=True)
    src=work/"original-1024"
    prior=json.loads((P20/"c01/original/comparison.json").read_text())
    with (src/"forecasts.jsonl").open("rb") as f,gzip.open(out/"pretrial.jsonl.gz","wb") as z:
        shutil.copyfileobj(f,z)
    rows=[]
    predicted_u=[]
    for forecast,old in zip(map(json.loads,(src/"forecasts.jsonl").read_text().splitlines()),prior["trials"],strict=True):
        assert (forecast["attempt"],forecast["from"],forecast["to"])==(old["attempt"],old["parent"],old["to"])
        assert forecast["budget_m"]==prior["slip_budget_m"]
        parent=np.asarray(forecast["u_parent"])
        du=np.asarray(forecast["du_dprogress"]).reshape(parent.shape)*(forecast["to"]-forecast["from"])
        predicted_u.append([parent+0.5*du,parent+du])
        ratio=np.abs(forecast["error_m"]).max(1)/forecast["budget_m"]
        pts=np.flatnonzero(ratio>1).tolist()
        rows.append(dict(attempt=old["attempt"],parent=old["parent"],to=old["to"],accepted=old["accepted"],
            p20_points=old["predicted"],tangent_points=pts,actual_points=old["actual"],
            p20_ratio=old["predicted_ratio"],tangent_ratio=ratio.tolist(),actual_ratio=old["actual_ratio"],
            tangent_argmax=int(ratio.argmax()),actual_argmax=old["actual_argmax"]))
    np.savez_compressed(out/"predicted-displacements.npz",attempt=[r["attempt"] for r in rows],
                        progress=[[.5*(r["parent"]+r["to"]),r["to"]] for r in rows],u_m=predicted_u)
    def metrics(key):
        rej=[r for r in rows if not r["accepted"]]
        fp=[r["attempt"] for r in rows if r["accepted"] and r[key]]
        return dict(rejections=len(rej),detected=sum(bool(r[key]) for r in rej),
            rejected_actual_covered=sum(set(r["actual_points"])<=set(r[key]) for r in rej),
            exact_rejected=sum(r[key]==r["actual_points"] for r in rej),false_positive_attempts=fp,
            false_points={p:sum(p in r[key] and p not in r["actual_points"] for r in rows)
                          for p in (0,19,24,28,30,31)})
    assert len(rows)==101 and metrics("p20_points")["detected"]==15
    # Counts include any charged nonlinear evaluation from the replay itself.
    charges={}
    with (src/"trace").open() as f:
        for line in f:
            if not line.startswith("{"):
                continue
            r=json.loads(line)
            if "accepted" in r:
                s=r["stage"]
            elif "charge" in r:
                s=("geostatic","shear","open","recontact","reverse","reload","return")[r["stage"]]
            else:
                continue
            charges[s]=charges.get(s,0)+1
    assert charges==prior["charges"] and max(charges.values())<=1787<=2065
    false_positives=[dict(attempt=r["attempt"],parent=r["parent"],to=r["to"],
        old_points=r["p20_points"],tangent_points=r["tangent_points"],actual_points=r["actual_points"],
        peak_ratio=[max(r[k]) for k in ("p20_ratio","tangent_ratio","actual_ratio")],
        ratios_by_point={p:[r[k][p] for k in ("p20_ratio","tangent_ratio","actual_ratio")]
            for p in sorted(set(r["p20_points"]+r["tangent_points"]+[0,28,30]))})
        for r in rows if r["accepted"] and r["p20_points"]]
    (out/"false-positive-recheck.json").write_text(json.dumps(false_positives,indent=2)+"\n")
    (out/"forecast-score.json").write_text(json.dumps(dict(p20=metrics("p20_points"),tangent=metrics("tangent_points"),
        charges=charges,guard=prior["guard"],predictions=len(rows),trials=rows),indent=2)+"\n")


if __name__=="__main__":
    run(Path(sys.argv[1]),Path(sys.argv[2]))
