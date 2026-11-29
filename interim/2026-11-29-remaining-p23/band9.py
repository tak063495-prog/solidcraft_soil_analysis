"""Evaluate the observer from archived pre-trial inputs. Score in a separate operation."""
from destination import OUT
import gzip
import json
from pathlib import Path
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
P22 = HERE.with_name("2026-11-29-remaining-p22")
sys.path.insert(0,str(P22))
from material import P20, P21, P7, local, read, save


def predict(work):
    sys.path.insert(0,str(P21))
    from point_slip import grid
    # Single fixed output coordinate from the prefix, before ANY band-9 proposal.
    acc = grid(1024,"accumulated")[5*256+143]
    assert np.all(acc>0), acc
    with gzip.open(P21/"c01/original/pretrial.jsonl.gz","rt") as f:
        forecasts = list(map(json.loads,f))
    system = read(P7/"c01/original1024/input.json")["joint_system"]
    mat = system["joints"][0]["material"]
    counts = {r["attempt"] for r in forecasts}
    with gzip.open(P20/"c01/original/trace.jsonl.gz","rt") as stream:
        parents = {r["attempt"]:r for line in stream if line.startswith('{"') and '"p18_parent"' in line
                   and (r:=json.loads(line))["attempt"] in counts and .5625<=r["p18_parent"]<.625}
    assert len(parents)==len(forecasts)==101
    rows = []
    for trial in forecasts:
        n = trial["attempt"]
        row = parents[n]
        assert row["p18_parent"] == trial["from"]
        states = []
        for i,(status,jump,normal,traction) in enumerate(row["points"]):
            q = np.array(traction)
            qn = q@normal
            shear = q-qn*np.array(normal)
            energy = .5*(qn**2/mat["normal_stiffness_kpa_m"]+shear@shear/mat["tangential_stiffness_kpa_m"])
            # Translation of jump by the birth offset, of cumulative work by its
            # starting value and of slip by its parent. No constitutive parameter changes.
            states.append(dict(normal=normal,jump_m=jump,traction_kpa=traction,
                plastic_slip_m=[0.]*3,accumulated_plastic_slip_m=float(acc[i]),
                plastic_dissipation_kpa_m=0.,numerical_dissipation_kpa_m=0.,
                endpoint_work_kpa_m=energy,status=status))
        start = np.array([s["jump_m"] for s in states])
        delta = np.array(trial["jump_rate_m"])*(trial["to"]-trial["from"])
        def error(native):
            end = start+delta
            coarse = local(work,system,states,end,history_bisection=native)
            half = local(work,system,states,start+.5*delta,history_bisection=native)
            fine = local(work,system,[path[-1] for path in half],end,history_bisection=native)
            slip = lambda paths:np.array([p[-1]["plastic_slip_m"] for p in paths])
            return slip(coarse)-slip(fine), [len(p)-1 for p in coarse]
        e4,_ = error(False)
        residual = np.max(abs(e4-np.asarray(trial["error_m"])))
        np.testing.assert_allclose(e4,trial["error_m"],rtol=0,atol=2e-17)
        e8,parts = error(True)
        ratios = abs(e8).max(1)/trial["budget_m"]
        rows.append(dict(attempt=n,parent=trial["from"],to=trial["to"],budget_m=trial["budget_m"],
                         ratios=ratios.tolist(),predicted=np.flatnonzero(ratios>1).tolist(),
                         coarse_partitions=parts,legacy_max_error_m=residual))
    with gzip.open(OUT/"c01/original/pretrial-input-forecasts.jsonl.gz","wt") as f:
        for r in rows:
            print(json.dumps(r,separators=(",",":")),file=f)


def score():
    actual = read(P21/"c01/original/forecast-score.json")
    with gzip.open(OUT/"c01/original/pretrial-input-forecasts.jsonl.gz","rt") as f:
        rows = list(map(json.loads,f))
    comparisons = []
    for r,a in zip(rows,actual["trials"],strict=True):
        assert (r["attempt"],r["parent"],r["to"])==(a["attempt"],a["parent"],a["to"])
        p,observed = set(r["predicted"]),set(a["actual_points"])
        comparisons.append(dict(attempt=r["attempt"],accepted=a["accepted"],predicted=sorted(p),
            observed=sorted(observed),missing=sorted(observed-p),extra=sorted(p-observed)))
    six = read(P22/"c01/original/residual-summary.json")
    for a in six:
        row, = [r for r in rows if r["attempt"]==a["attempt"]]
        assert row["predicted"]==a["predicted_geometry_native_partition_points"]
    save(OUT/"c01/original/band9-score.json",dict(count=len(rows),
        predicted_from_archived_pretrial_inputs=True,live_new_forecasts=0,nonlinear_trials_added=0,
        trial_false_positive=[r["attempt"] for r in comparisons if r["predicted"] and r["accepted"]],
        trial_false_negative=[r["attempt"] for r in comparisons if not r["predicted"] and not r["accepted"]],
        exact_points=sum(r["predicted"]==r["observed"] for r in comparisons),
        rejected_exact=sum(not r["accepted"] and r["predicted"]==r["observed"] for r in comparisons),
        missing_points=sum(len(r["missing"]) for r in comparisons),extra_points=sum(len(r["extra"]) for r in comparisons),
        prior_charges=actual["charges"],results=comparisons))


if __name__ == "__main__":
    if sys.argv[1]=="predict":
        predict(Path(sys.argv[2]).resolve())
    elif sys.argv[1]=="score":
        score()
