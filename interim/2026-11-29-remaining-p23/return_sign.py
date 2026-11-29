"""Attribute first negative dots on each of the two measured grids."""
from destination import OUT
import json
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
P21 = HERE.with_name("2026-11-29-remaining-p21")
P22 = HERE.with_name("2026-11-29-remaining-p22")


def run():
    origins = json.loads((P22/"c01/original/origins.json").read_text())
    rows = []
    with np.load(P21/"c01/original/return-point-differences.npz") as data:
        times = data["progress"]
        for field in ("plastic_slip", "accumulated"):
            gaps = data[field+"_differences_m"]
            for grid, mask in (("trial", data["common_trial_end"]), ("including_mid", times > 0)):
                idx = np.flatnonzero(mask | (times == 0))
                for p, t in origins[f"{field}/{grid}"]["first_new"].items():
                    p = int(p)
                    dot = data[field+"_dot_m2"][idx, p]
                    j = np.flatnonzero(dot < 0)[0]
                    left, right = idx[j-1:j+1]
                    assert times[right] == t and dot[j-1] >= 0
                    old, new = gaps[:,left,p], gaps[:,right,p]
                    native = data[field+"_native_m"][:,[left,right],p]
                    increments = (native[:,1]-native[:,0]).reshape(3,-1)
                    np.testing.assert_allclose(new-old,-np.diff(increments,axis=0),atol=1e-18)
                    da, db = new-old
                    ma, mb = (new+old)/2
                    change = [float(da@mb), float(ma@db)]
                    np.testing.assert_allclose(sum(change), dot[j]-dot[j-1], atol=1e-32)
                    rows.append(dict(field=field,grid=grid,point=p,left=times[left],right=t,
                        gap_before_m=old.tolist(),gap_after_m=new.tolist(),
                        slip_increment_by_level_m=increments.tolist(),
                        dot_before_m2=dot[j-1],dot_after_m2=dot[j],
                        symmetric_change_m2=change,
                        update_only_256_512_m2=float(new[0]@old[1]),
                        update_only_512_1024_m2=float(old[0]@new[1]),
                        dominant_decrease=["256-512","512-1024"][int(np.argmin(change))]))
    (OUT/"c01/original/first-negative.json").write_text(json.dumps(rows,indent=2)+"\n")


if __name__ == "__main__":
    run()
