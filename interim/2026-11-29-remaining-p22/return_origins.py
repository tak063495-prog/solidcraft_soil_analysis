"""Count negative endpoints and partition each dot product using its return-entry gaps."""
import csv
import gzip
import json

import numpy as np

from material import OUT, P21


def run():
    out = OUT / "c01/original"
    summary = {}
    with np.load(P21 / "c01/original/return-point-differences.npz") as data, gzip.open(
        out / "return-intervals.csv.gz", "wt"
    ) as stream:
        writer = csv.writer(stream)
        writer.writerow(["field","grid","left","right","entry_negative_right_points",
                         "first_negative_points","later_negative_right_points","reentered_points",
                         "exited_points","continuous_from_entry_points","entry_cohort_dot_m2",
                         "later_cohort_dot_m2","entry_value_on_negative_m2","change_since_entry_on_negative_m2",
                         "change_over_interval_on_negative_m2","continuous_from_entry_dot_m2",
                         "first_negative_dot_m2","reentered_dot_m2","negative_at_both_ends_dot_m2"])
        times = data["progress"]
        for field in ("plastic_slip", "accumulated"):
            dot = data[field + "_dot_m2"]
            gaps = data[field + "_differences_m"]
            np.testing.assert_array_equal(dot, (gaps[0] * gaps[1]).sum(-1))
            for label, mask in (("trial", data["common_trial_end"]), ("including_mid", times > 0)):
                indices = np.flatnonzero(mask)
                assert len(indices) == {"trial":275,"including_mid":531}[label]
                entry = dot[0] < 0
                first = {int(p):0. for p in np.flatnonzero(entry)}
                previous = 0
                continuous = entry.copy()
                sums = np.zeros(2)
                counts = np.zeros(2, dtype=int)
                for i in indices:
                    negative = dot[i] < 0
                    before = dot[previous] < 0
                    new = [int(p) for p in np.flatnonzero(negative) if int(p) not in first]
                    for p in new:
                        first[p] = float(times[i])
                    entered = np.flatnonzero(negative & ~before)
                    reentered = sorted(set(map(int,entered))-set(new))
                    continuous &= negative
                    groups = [negative & entry, negative & ~entry]
                    values = np.array([dot[i,g].sum() for g in groups])
                    counts += [g.sum() for g in groups]
                    sums += values
                    # Symmetric product identity for the two adjacent-level gap vectors.
                    def change(j):
                        delta = gaps[:,i] - gaps[:,j]
                        mean = (gaps[:,i] + gaps[:,j]) / 2
                        return (delta[0]*mean[1] + mean[0]*delta[1]).sum(-1)
                    diff = change(0)
                    np.testing.assert_allclose(dot[0]+diff,dot[i],atol=2e-30,rtol=1e-12)
                    ids = lambda m: " ".join(map(str,np.flatnonzero(m)))
                    writer.writerow([field,label,times[previous],times[i],ids(groups[0])," ".join(map(str,new)),
                        ids(groups[1])," ".join(map(str,reentered)),ids(before & ~negative),ids(continuous),
                        *values,dot[0,negative].sum(),diff[negative].sum(),change(previous)[negative].sum(),
                        dot[i,continuous].sum(),dot[i,new].sum(),dot[i,reentered].sum(),dot[i,before & negative].sum()])
                    previous = i
                summary[f"{field}/{label}"] = dict(entry_points=np.flatnonzero(entry).tolist(),
                    first_new={p:t for p,t in first.items() if t>0},entry_and_later_counts=counts.tolist(),
                    entry_and_later_negative_sum_m2=sums.tolist(),endpoints=len(indices))
    (out/"origins.json").write_text(json.dumps(summary,indent=2)+"\n")


if __name__ == "__main__":
    run()
