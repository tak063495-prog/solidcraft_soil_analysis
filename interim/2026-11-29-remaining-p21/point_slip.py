"""Join measured accepted spans exactly and decompose the two-level-pair inner product."""
import csv
import gzip
import hashlib
import json
from pathlib import Path
import sys
import zipfile

import numpy as np

HERE=Path(__file__).resolve().parent
P20=HERE.with_name("2026-11-28-remaining-p20")
sys.path.insert(0,str(P20))
from original import field_bytes, measure, save

LEVELS=(256,512,1024)
STATUS=["open","stick","slip"]


def states(folder,stage,targets=None):
    name={5:"reload",6:"return"}[stage]
    with (folder/"trace").open() as f:
        spans={(r["from"],r["to"]) for line in f if line.startswith("{") and
               (r:=json.loads(line)).get("stage")==name and r.get("accepted")}
    accepted={v for _,v in spans}
    data={}
    with (folder/"samples.jsonl").open() as stream:
        for line in stream:
            row=json.loads(line)
            a,m,b=row["span"]
            if row["stage"]!=stage or (a,b) not in spans:
                continue
            for t,k in ((a,"left"),(m,"mid"),(b,"right")):
                if row[k] is not None and (targets is None or t in targets):
                    if t in data:
                        assert row[k]==data[t]
                    data[t]=row[k]
    return accepted,data


def grid(n,k):
    base=P20/"c01/original"
    folder=base if n==1024 else base/"same-environment"/str(n)
    mask="fields-xor-p7-alternate1024.zip" if n==1024 else "fields-xor-p7-original.zip"
    raw=np.frombuffer(field_bytes(n,"alternate" if n==1024 else "original",k),"u1")
    with zipfile.ZipFile(folder/mask) as z:
        if k+".bin" in z.namelist():
            raw=raw^np.frombuffer(z.read(k+".bin"),"u1")
    meta=json.loads((folder/"manifest.json").read_text())["fields"][k]
    assert hashlib.sha256(raw).hexdigest()==meta["sha256"]
    return raw.view(meta["dtype"]).reshape(1792,*meta["shape"])


def run(work,out):
    out.mkdir(exist_ok=True,parents=True)
    ends,raw=zip(*(states(work/f"original-{n}",6) for n in LEVELS),strict=True)
    ts=sorted(set.intersection(*(set(v) for v in raw)))
    outer=set.intersection(*ends)
    assert outer<=set(ts) and set(np.arange(1,257)/256)<=outer and ts[0]==0 and ts[-1]==1
    points=[[v[t] for t in ts] for v in raw]
    status=np.array([[[STATUS.index(p[0]) for p in row] for row in level] for level in points],dtype=np.uint8)
    report={}
    columns=dict(progress=ts,common_trial_end=[t in outer for t in ts],contact_status=status)
    archived=json.loads((P20/"c01/original/same-environment/gates.json").read_text())
    assert (archived["common_coordinates"],archived["passed_fields"],len(archived["fields"]))==(1792,11,22)
    ix=np.searchsorted(ts,np.arange(1,257)/256)
    for i,n in enumerate(LEVELS):
        np.testing.assert_array_equal(status[i,ix],grid(n,"contact_status")[-256:])
    with gzip.open(out/"opposing-points.csv.gz","wt") as f:
        w=csv.writer(f)
        w.writerow(["field","progress","point","common_trial_end","gate_coordinate","status_256",
                    "status_512","status_1024","coarse_fine_dot_m2","gap_256_512_m","gap_512_1024_m"])
        for k,j in (("plastic_slip",1),("accumulated",2)):
            vals=np.array([[[p[j] for p in r] for r in level] for level in points])
            for i,n in enumerate(LEVELS):
                np.testing.assert_array_equal(vals[i,ix],grid(n,k)[-256:])
            assert measure(k,vals[:,ix])==archived["fields"][k]["stages"]["return"]
            columns[k+"_native_m"]=vals
            if j==2:
                vals=vals[...,None]
            gaps=-np.diff(vals,axis=0)
            dots=(gaps[0]*gaps[1]).sum(-1)
            columns[k+"_differences_m"]=gaps
            columns[k+"_dot_m2"]=dots
            report[k]={}
            for label,sel in (("trial_ends",np.flatnonzero(columns["common_trial_end"])),
                              ("including_half_ends",np.arange(1,len(ts))),("gate",ix)):
                counts=(dots[sel]<0).sum(0)
                report[k][label]=dict(endpoints=len(sel),opposing_point_ends=int(counts.sum()),
                    negative_sum_m2=float(np.minimum(dots[sel],0).sum()),total_dot_m2=float(dots[sel].sum()),
                    points={int(p):dict(count=int(counts[p]),first=ts[sel[np.flatnonzero(dots[sel,p]<0)[0]]],
                        last=ts[sel[np.flatnonzero(dots[sel,p]<0)[-1]]],sum_negative_m2=float(np.minimum(dots[sel,p],0).sum()))
                        for p in np.flatnonzero(counts)})
                rr=report[k][label]
                neg=dots[sel]<0
                i,p=np.unravel_index(np.argmin(dots[sel]),neg.shape)
                i=sel[i]
                rr["most_negative"]=dict(point=int(p),end=ts[i],dot_m2=float(dots[i,p]),
                    statuses=[STATUS[s] for s in status[:,i,p]])
                groups={}
                for it,pt in zip(*np.nonzero(neg),strict=True):
                    tag="/".join(STATUS[s] for s in status[:,sel[it],pt])
                    g=groups.setdefault(tag,dict(count=0,dot_m2=0.))
                    g["count"]+=1
                    g["dot_m2"]+=float(dots[sel[it],pt])
                rr["opposing_by_contact_state"]=groups
                for pt,detail in rr["points"].items():
                    sign=np.r_[dots[0,pt]<0,neg[:,pt]]
                    entered=np.flatnonzero(sign[1:] & ~sign[:-1])
                    detail["negative_at_return_start"]=bool(sign[0])
                    detail["enters_negative_at"]=[ts[sel[j]] for j in entered]
            for i,p in zip(*np.nonzero(dots<0),strict=True):
                w.writerow([k,ts[i],p,ts[i] in outer,i in ix,*[STATUS[s] for s in status[:,i,p]],dots[i,p],
                            json.dumps(gaps[0,i,p].tolist()),json.dumps(gaps[1,i,p].tolist())])
    np.savez_compressed(out/"return-point-differences.npz",**columns)
    save(out/"return-summary.json",dict(common_with_start=len(ts),common_trial_ends=len(outer),fields=report))


if __name__=="__main__":
    run(Path(sys.argv[1]),Path(sys.argv[2]))
