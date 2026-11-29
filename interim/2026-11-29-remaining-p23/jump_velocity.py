"""Resolve the kink at a native N1024 half endpoint with the contact jump and equilibrium maps."""
from destination import OUT
import gzip
import json
from pathlib import Path
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
P22 = HERE.with_name("2026-11-29-remaining-p22")
P21 = HERE.with_name("2026-11-29-remaining-p21")
P18 = HERE.with_name("2026-11-28-remaining-p18")
sys.path.insert(0,str(HERE.with_name("2026-11-28-remaining-p16")))
from attribution import operators


def run(work):
    op,L = operators()
    refs = json.loads((P21/"c01/alternate/capacity-slip.json").read_text())
    sections = json.loads((P22/"c01/alternate/paired-material-intervals.json").read_text())
    with gzip.open(P22/"c01/alternate/native-half-states.jsonl.gz","rt") as f:
        archived = [r for r in map(json.loads,f) if r["level"]==1024]
    out = OUT/"c01/alternate"
    gate = json.loads((HERE.with_name("2026-11-28-remaining-p20")/"c01/alternate/gates.json").read_text())
    all_nodes = []
    common_grids = []
    results = []
    kt = op.system.kt
    for route in ("outer","middle"):
        native = {}
        sample = list(map(json.loads,(work/f"{route}-1024/samples.jsonl").read_text().splitlines()))
        with np.load(P18/f"c01/alternate/{route}-reload.npz") as q:
            accepted = {(a,b) for a,_,b in q["accepted_spans_1024"]}
            assert len(q["progress"])==641
            common_grids.append(set(q["progress"]))
            all_nodes.extend(set(q[f"accepted_spans_{n}"].ravel()) for n in (256,512,1024))
        g = gate[route]
        assert (g["common_coordinates"],len(g["fields"]),g["passed_fields"])==(1792,22,17)
        reference = {tuple(r["span"]):r for r in archived if r["route"]==route}
        for s in sample:
            a,m,b = s["span"]
            if (a,b) not in accepted:
                continue
            previous = reference[a,m,b]
            for key,t in (("left",a),("mid",m),("fine",b)):
                state = s[key]
                assert state["points"]==previous[key]["points"]
                if t in native:
                    assert state==native[t]
                native[t]=state
        times = sorted(native)
        save_keys = set()
        for p,t0,target in ((21,0.97705078125,0.9771728515625),(25,0.97802734375,0.9781494140625)):
            ix = times.index(t0)
            t = np.array(times[ix-1:ix+2])
            assert t[1]<target<=t[2]
            save_keys.update(t)
            vals = [native[x] for x in t]
            u = np.array([v["u"] for v in vals])
            j = np.array([v["points"][[21,25].index(p)]["jump_m"] for v in vals])
            traction = np.array([v["traction"] for v in vals])
            normal = np.array(vals[0]["points"][[21,25].index(p)]["normal"])
            P = np.eye(3)-np.outer(normal,normal)
            C = op.system.c[p]
            du = np.diff(u,axis=0)/np.diff(t)[:,None,None]
            dj = np.diff(j,axis=0)/np.diff(t)[:,None]
            predicted = du.reshape(2,-1)@C.T
            np.testing.assert_allclose(predicted,dj,atol=2e-14,rtol=1e-11)
            dv = np.diff(du,axis=0)[0]
            per_node = np.einsum("ani,ni->na",C.reshape(3,-1,3),dv)@P
            change = np.diff(dj@P,axis=0)[0]
            np.testing.assert_allclose(per_node.sum(0),change,rtol=1e-9,atol=4e-14)
            qt = np.diff(traction,axis=0)/np.diff(t)[:,None,None]
            # Differences of two equilibrium slopes cancel the affine reload lift.
            traction_contrib = (np.einsum("qad,qa->qd",L["u"],qt[1]-qt[0])@C.T)@P
            residual = change-traction_contrib.sum(0)
            direction = change/np.linalg.norm(change)
            node_projections = per_node@direction
            source_projections = traction_contrib@direction
            fields = []
            for ref in (r for r in refs if r["point"]==p and r["route"]==route):
                tau = np.array(ref["native_tangential_traction_kpa"])
                unit = tau/np.linalg.norm(tau,axis=-1)[...,None]
                v = unit[-1].mean(0)
                Q = np.eye(3)-np.outer(v,v)/(v@v)
                gap = -np.diff(tau,axis=0)
                sec = gap.sum(1)/np.linalg.norm(gap,axis=-1).sum(1)[:,None]
                w = -ref["weight_by_pair"][1]*sec[1]
                h = target-t0
                node_terms = kt[p]*h*(per_node@Q@w)
                r0,r1 = [next(s for s in sections if s["route"]==route and s["field"]==ref["field"]
                    and s["point"]==p and s[k]==t0) for k in ("right","left")]
                assert r0["right"]-r0["left"] == r1["right"]-r1["left"] == h
                ref_change = r1["weighted_jump"]-r0["weighted_jump"]
                # Coarser levels may also have a half endpoint here.
                fields.append(dict(field=ref["field"],weighted_jump_before=r0["weighted_jump"],
                    weighted_jump_after=r1["weighted_jump"],weighted_flow_before=r0["weighted_flow"],
                    weighted_flow_after=r1["weighted_flow"],N1024_jump_change=float(node_terms.sum()),
                    other_levels_jump_change=ref_change-node_terms.sum(),
                    weighted_node_contributions=node_terms.tolist()))
            mask = np.any(C.reshape(3,-1,3)!=0,axis=(0,2))
            results.append(dict(route=route,point=p,halves=t.tolist(),first_positive_interval=[t0,target],
                tangential_jump_velocity_m=(dj@P).tolist(),velocity_change_m=change.tolist(),
                contributing_nodes=np.flatnonzero(mask).tolist(),node_vectors_m=per_node[mask].tolist(),
                node_projection_on_change_m=node_projections[mask].tolist(),
                traction_source_projection_on_change_m=source_projections.tolist(),
                traction_point_vectors_m=traction_contrib.tolist(),equilibrium_residual_m=residual.tolist(),
                max_jump_rate_replay_error_m=float(abs(predicted-dj).max()),fields=fields))
        with gzip.open(out/f"{route}-equilibria.json.gz","wt") as f:
            json.dump([dict(progress=float(t),**native[t]) for t in sorted(save_keys)],f,separators=(",",":"))
    common = set.intersection(*all_nodes)
    assert len(common)==641 and all(times==common for times in common_grids)
    (out/"velocity.json").write_text(json.dumps(results,indent=2,allow_nan=False)+"\n")


if __name__ == "__main__":
    run(Path(sys.argv[1]))
