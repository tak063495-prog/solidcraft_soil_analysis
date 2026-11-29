"""Join the ten point-272 stops to every available p20/p21 NC payload and endpoint hash."""
from collections import Counter
import csv
import gzip
import hashlib
import json

from material import HERE, OUT, P20, P21, read, save


def run():
    ledger = list(map(json.loads,(P20/"nc/global.jsonl").read_text().splitlines()))
    endpoints = {}
    for p in sorted((P20/"nc").glob("*-end.json.gz")):
        with gzip.open(p,"rt") as f:
            state = json.load(f)
        endpoints[p.name]=dict(state_hash=state["state_hash"],keys=list(state),
            active_state_count=len(state["active_material_states"]),
            material_state_keys=list(state["active_material_states"][272]))
    counts = Counter()
    schemas = set()
    with gzip.open(P20/"nc/point351.jsonl.gz","rt") as stream:
        for row in map(json.loads,stream):
            counts[row["total"]]+=1
            schemas.add(tuple(sorted(row["trace"])))
    with (P21/"nc/rejected-intervals.csv").open() as stream:
        stops=[r for r in csv.DictReader(stream) if r["point"]=="272"]
    pairs = {a["total"]:(a,b) for a,b in zip(ledger[::2],ledger[1::2],strict=True)}
    summary=read(P20/"nc/summary.json")
    assert (summary["cumulative"],summary["rtol"],summary["atol"])==(2000,5e-9,1e-14)
    rows=[]
    for r in stops:
        n=int(r["trial"])
        a,b=pairs[n]
        c,d=pairs[int(r["next_accepted_trial"])]
        assert not b["accepted"] and "active point 272" in b["reason"] and d["accepted"]
        assert a["parent_hash"]==b["end_hash"]==c["parent_hash"]==r["parent_hash"]
        assert c["width_m"]==a["width_m"]/2 and not counts[n] and not b["point351_live"]
        matching=[k for k,v in endpoints.items() if v["state_hash"]==r["parent_hash"]]
        starts=[k for k,v in summary["paths"].items() if v["start_hash"]==r["parent_hash"]]
        assert not matching and not starts
        rows.append(dict(trial=n,series=r["path"],parent_hash=r["parent_hash"],
            matching_saved_final_states=matching,matching_initial_hashes=starts,reason=b["reason"],iterations=b["iterations"],
            rejected_width_mm=a["width_m"]*1000,accepted_trial=c["total"],
            accepted_half_width_mm=c["width_m"]*1000,point351_trace_rows_at_rejection=counts[n],
            multiplier_rejected=None,multiplier_half=None))
    assert len(rows)==10
    save(OUT/"nc/input-audit.json",dict(files={str(p.relative_to(HERE.parent)):hashlib.sha256(
        p.read_bytes()).hexdigest() for source in (P20,P21) for p in sorted((source/"nc").iterdir())},
        global_record_keys=[list(r) for r in ledger[:2]],point351_schemas=sorted(schemas),
        producer_evidence={"p20/nc.py":"only point351 strain is selected and only the four end checkpoints are serialized",
            "p16/nc_instrument.py":"local matrix capture requires index==351 and matching strain",
            "p21/nc_intervals.py":"joins p20 ledger to the point351 candidate stream",
            "p20/checks/nc.log":read(P20/"checks/nc.log")},
        saved_final_states=endpoints,stops=rows,rtol=summary["rtol"],atol=summary["atol"],
        missing=["point-272 trial-specific parent and tangent-perturbed strain input",
                 "point-272 midpoint local matrix and RHS","local iterate, direction and line-search candidates"],
        cumulative=2000,global_trials_added=0,material_only_replays=0))


if __name__=="__main__":
    run()
