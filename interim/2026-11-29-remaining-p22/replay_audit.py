"""Cross-check every charged event against the p21 trajectory digest."""
from collections import Counter
import gzip
import hashlib
import json
from pathlib import Path
import sys

from material import HERE, OUT, P21, P20, read, save


def run(work):
    routes = {}
    mesh = read(HERE.parents[1]/"examples/joint-water-column-tet10-mesh.json")
    elements = len(mesh["tetrahedra"])
    assert elements==12
    for file in sorted((OUT/"checks").glob("*-audit.json")):
        name=file.name.removesuffix("-audit.json")
        replay=read(file)
        assert replay==read(P21/"checks"/file.name)
        stages=[r["stage"] for r in replay["stages"]]
        charges=Counter()
        with (work/name/"trace").open() as f:
            for line in f:
                if line.startswith("{"):
                    r=json.loads(line)
                    if "accepted" in r:
                        charges[r["stage"]]+=1
                    elif "charge" in r:
                        charges[stages[r["stage"]]]+=1
        assert set(charges)==set(stages) and max(charges.values())<=1787<=(2065*elements+11)//12
        time=read(OUT/"checks"/(name+".log"))
        assert time["seconds"]<86400 and time["exit_code"]==0
        routes[name]=dict(charges=charges,trace_sha256=replay["trace_sha256"],**time)
    assert len(routes)==7
    assert routes["original-1024"]["charges"]==read(P20/"c01/original/comparison.json")["charges"]
    with (work/"original-1024/forecasts.jsonl").open("rb") as fresh, gzip.open(
        P21/"c01/original/pretrial.jsonl.gz","rb"
    ) as archived:
        digest = hashlib.file_digest(fresh,"sha256").hexdigest()
        assert digest==hashlib.file_digest(archived,"sha256").hexdigest()
    save(OUT/"checks/replay.json",dict(routes=routes,pretrial_predictions_sha256=digest,
        elements=elements,stage_cap=1787,
        mesh_budget=2065,fixed_default=2000,guard=1/65536,additional_nonlinear_trials=0,
        p19_control_for_point_19=False,historical_landing_table=False))


if __name__=="__main__":
    run(Path(sys.argv[1]).resolve())
