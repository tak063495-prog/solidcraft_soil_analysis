"""Pair every p20 material stop with the two surrounding converged equilibria."""
from collections import Counter, defaultdict
import csv
import gzip
import json
from pathlib import Path
import re
import sys

HERE=Path(__file__).resolve().parent
P20=HERE.with_name("2026-11-28-remaining-p20")/"nc"


def run(out):
    out.mkdir(exist_ok=True,parents=True)
    meta=json.loads((P20/"summary.json").read_text())
    assert (meta["cumulative"],meta["rtol"],meta["atol"])==(2000,5e-9,1e-14)
    records=list(map(json.loads,(P20/"global.jsonl").read_text().splitlines()))
    paths=defaultdict(list)
    for a,b in zip(records[::2],records[1::2],strict=True):
        assert a["total"]==b["total"] and a["path"]==b["path"]
        paths[a["path"]].append((a,b))
    local=defaultdict(list)
    with gzip.open(P20/"point351.jsonl.gz","rt") as f:
        for row in map(json.loads,f):
            if "alpha" in row["trace"]:
                local[row["total"]].append(row["trace"])
    fields=("lambda_tangent","signed_stiffness","sigma_min","sigma_next","bordered_min","projection_kn","partitions_max","plastic_points")
    rows=[]
    for path,seq in paths.items():
        before=None
        for i,(a,b) in enumerate(seq):
            if b["accepted"]:
                before=(a,b)
                continue
            assert before is not None and a["parent_hash"]==before[1]["end_hash"]==b["end_hash"]
            assert a["arc_m"]==b["arc_m"]==before[1]["arc_m"] and b["equilibrium_tangent"] is None
            assert b["delta_lambda"]==0 and a["lambda_before"]==b["lambda_after"]
            point=int(re.search(r"active point (\d+), tangent:",b["reason"])[1])
            after=next(((c,d) for c,d in seq[i+1:] if d["accepted"]),None)
            first=seq[i+1][0] if i+1<len(seq) else None
            if first:
                assert first["parent_hash"]==a["parent_hash"] and first["width_m"]==a["width_m"]/2
            d=b["point351_live"]
            candidates=local[a["total"]]
            if point==351:
                assert all(t["multiplier"]<0 for t in candidates) and len(candidates)>0
                assert d[0]["matched"] and abs(d[0]["direction"]-d[0]["schur"])<=1e-14+5e-9*abs(d[0]["direction"])
            else:
                assert point==272 and not candidates and not d
            r=dict(path=path,point=point,trial=a["total"],parent_trial=before[0]["total"],
                parent_hash=a["parent_hash"],arc_left_m=a["arc_m"],attempted_width_m=a["width_m"],
                attempted_right_m=a["arc_m"]+a["width_m"],consumed_m=0,
                next_trial=first["total"] if first else None,next_width_m=first["width_m"] if first else None,
                next_accepted_trial=after[0]["total"] if after else None,
                next_accepted_width_m=after[0]["width_m"] if after else None,
                next_accepted_arc_m=after[1]["arc_m"] if after else None,
                lambda_left=a["lambda_before"],lambda_right=after[1]["lambda_after"] if after else None,
                predictor_secant_lambda=a["predictor_secant_lambda"],
                local_candidates_351=len(candidates),negative_multiplier_351=sum(t["multiplier"]<0 for t in candidates),
                positive_pressure_351=sum(t["pressure"]>0 for t in candidates),
                first_denominator_351=d[0]["denominator"] if d else None,
                first_multiplier_direction_351=d[0]["direction"] if d else None)
            for label,pair in (("parent",before),("next_accepted",after)):
                live=pair[1]["point351_live"][0] if pair else None
                r[label+"_351_denominator"]=live["denominator"] if live else None
                r[label+"_351_multiplier_direction"]=live["direction"] if live else None
                if live:
                    assert live["denominator"]<0 and live["direction"]>0 and live["matched"]
                    assert abs(live["direction"]-live["schur"])<=1e-14+5e-9*abs(live["direction"])
            r["minimum_alpha_351"]=min((t["alpha"] for t in candidates),default=None)
            for key in fields:
                left=before[1]["equilibrium_tangent"][key]
                right=after[1]["equilibrium_tangent"][key] if after else None
                r.update({key+"_left":left,key+"_right":right,key+"_change":right-left if after else None})
            rows.append(r)
    assert Counter(r["point"] for r in rows)=={351:154,272:10}
    with (out/"rejected-intervals.csv").open("w") as f:
        w=csv.DictWriter(f,fieldnames=rows[0],lineterminator="\n");w.writeheader();w.writerows(sorted(rows,key=lambda r:r["trial"]))
    stat={}
    for point in (351,272):
        take=[r for r in rows if r["point"]==point]
        def bounds(k):
            values=[r[k] for r in take if r[k] is not None]
            return [min(values),max(values)] if values else None
        stat[point]=dict(count=len(take),paths=dict(Counter(r["path"] for r in take)),
            missing_right=[r["trial"] for r in take if r["next_accepted_trial"] is None],
            candidates=sum(r["local_candidates_351"] for r in take),
            ranges={k:bounds(k) for k in ("arc_left_m","attempted_right_m","attempted_width_m",
                "next_accepted_width_m","lambda_tangent_left","lambda_tangent_right","lambda_tangent_change",
                "signed_stiffness_change","first_denominator_351","first_multiplier_direction_351",
                "parent_351_denominator","next_accepted_351_denominator","next_accepted_351_multiplier_direction")})
    (out/"summary.json").write_text(json.dumps(dict(points=stat,global_attempts_added=0,
        cumulative=meta["cumulative"],rtol=meta["rtol"],atol=meta["atol"]),indent=2)+"\n")


if __name__=="__main__":
    run(Path(sys.argv[1]))
