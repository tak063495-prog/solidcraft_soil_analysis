"""Check p21 evidence without running a nonlinear trajectory."""
import csv
import gzip
import json
import os
from pathlib import Path
import unittest

import numpy as np

from face import support
from point_slip import HERE, P20, LEVELS, grid, STATUS

OUT=Path(os.environ.get("P21_RESULTS",HERE))


def read(path):
    return json.loads(path.read_text())


class Evidence(unittest.TestCase):
    def test_disk_box_support_encloses_feasible_points(self):
        # Exercise both displacement signs, disk-only, box-only and clipped extrema.
        rng=np.random.default_rng(41)
        lo=-rng.uniform(.05,1.6,(40,2)); hi=rng.uniform(.05,1.6,(40,2))
        mid=rng.uniform(-.02,.02,(40,2))
        a,b=rng.normal(size=(2,40,16))
        rad=rng.uniform(.05,1.4,40)
        upper=support(a,b,lo,hi,mid,rad)
        for angle in np.linspace(0,2*np.pi,501):
            v=np.array([np.cos(angle),np.sin(angle)])
            limit=np.min(np.where(v>=0,hi-mid,lo-mid)/np.where(v==0,1e-100,v),axis=1)
            # A zero direction component imposes no side constraint.
            if (v==0).any():
                j=np.flatnonzero(v)[0]
                limit=(hi[:,j]-mid[:,j] if v[j]>0 else lo[:,j]-mid[:,j])/v[j]
            h=np.minimum(limit,rad)[:,None]*(v[0]*a+v[1]*b)
            self.assertTrue(np.all(upper>=h-1e-14))

    def test_face_factorial(self):
        doc=read(OUT/"c02/summary.json")
        for key,item in doc.items():
            cases=item["cases"]
            base=cases.get("p20",cases.get("incoming"))
            for k in ("directions","radius","both"):
                self.assertLess(cases[k]["image_nm"],base["image_nm"])
            for k,row in cases.items():
                self.assertAlmostEqual(row["image_nm"]-10,row["excess_nm"],places=12)
                self.assertEqual(row["included"],row["excess_nm"]<0)
            delta=item["change_in_signed_excess"]
            self.assertAlmostEqual(delta["radius_alone_nm"]+delta["directions_after_radius_nm"],delta["both_nm"])
            self.assertAlmostEqual(delta["directions_alone_nm"]+delta["radius_after_directions_nm"],delta["both_nm"])
            self.assertEqual(cases["both"]["full_history_relative_upper"],None)

    def test_signed_contributions(self):
        folder=OUT/"c01/original"
        doc=read(folder/"return-summary.json")
        with np.load(folder/"return-point-differences.npz") as f:
            ix=np.searchsorted(f["progress"],np.arange(1,257)/256)
            for j,n in enumerate(LEVELS):
                np.testing.assert_array_equal(f["contact_status"][j,ix],grid(n,"contact_status")[-256:])
            for k in ("plastic_slip","accumulated"):
                gaps=f[k+"_differences_m"]
                dot=(gaps[0]*gaps[1]).sum(-1)
                np.testing.assert_array_equal(dot,f[k+"_dot_m2"])
                self.assertEqual((dot[ix]<0).sum(),doc["fields"][k]["gate"]["opposing_point_ends"])
                vals=np.stack([grid(n,k)[-256:] for n in LEVELS])
                np.testing.assert_array_equal(gaps[:,ix].reshape(2,256,-1),(-np.diff(vals,axis=0)).reshape(2,256,-1))
        with gzip.open(folder/"opposing-points.csv.gz","rt") as f:
            for r in csv.DictReader(f):
                self.assertLess(float(r["coarse_fine_dot_m2"]),0)
                self.assertTrue(all(r["status_"+str(n)] in STATUS for n in LEVELS))

    def test_pretrial_forecasts(self):
        folder=OUT/"c01/original"
        d=read(folder/"forecast-score.json")
        p20=read(P20/"c01/original/comparison.json")
        self.assertEqual(d["charges"],p20["charges"])
        self.assertEqual((d["guard"],d["predictions"]),(1/65536,101))
        with gzip.open(folder/"pretrial.jsonl.gz","rt") as f:
            for a,b,c in zip(map(json.loads,f),d["trials"],p20["trials"],strict=True):
                self.assertEqual((a["attempt"],a["from"],a["to"]),(c["attempt"],c["parent"],c["to"]))
                np.testing.assert_array_equal(np.max(np.abs(a["error_m"]),axis=1)/a["budget_m"],b["tangent_ratio"])
                self.assertEqual(np.flatnonzero(np.array(b["tangent_ratio"])>1).tolist(),b["tangent_points"])
                self.assertEqual((b["actual_points"],b["accepted"]),(c["actual"],c["accepted"]))
                self.assertLess(a["linear_relative_residual"],1e-12)

    def test_capacity_slip_identity(self):
        rows=read(OUT/"c01/alternate/capacity-slip.json")
        self.assertEqual(len(rows),8)
        for r in rows:
            terms=r["length_change_terms_kpa"]
            np.testing.assert_allclose(np.sum(list(terms.values()),axis=0),r["pair_length_change_kpa"],rtol=1e-6,atol=5e-13)
            w=np.asarray(r["weight_by_pair"])
            split=r["slip_rotation_split"]
            np.testing.assert_allclose(np.array(split["pair_accumulated_increment_kpa"])+split["pair_projected_direction_kpa"],
                                       terms["slip_rotation"],rtol=1e-7,atol=5e-14)
            np.testing.assert_allclose(split["magnitude_from_accumulated_increment"]+split["magnitude_from_projected_direction"],
                                       r["magnitude_contributions"]["slip_rotation"],rtol=1e-7,atol=5e-14*np.linalg.norm(w,1))
            for k,v in terms.items():
                self.assertEqual(np.diff(w*np.array(v))[0],r["magnitude_contributions"][k])
            np.testing.assert_allclose(sum(r["magnitude_contributions"].values()),r["measured_magnitude_contribution"],
                rtol=1e-7,atol=5e-13*np.linalg.norm(w,1))

    def test_nc_matches_saved_equilibria(self):
        with (OUT/"nc/rejected-intervals.csv").open() as f:
            rows=list(csv.DictReader(f))
        ledger=list(map(json.loads,(P20/"nc/global.jsonl").read_text().splitlines()))
        starts={r["total"]:r for r in ledger[::2]}
        ends={r["total"]:r for r in ledger[1::2]}
        self.assertEqual({int(r["trial"]) for r in rows},{t for t,v in ends.items() if not v["accepted"]})
        for r in rows:
            t=int(r["trial"]);p=int(r["parent_trial"])
            self.assertEqual(starts[t]["parent_hash"],ends[t]["end_hash"])
            self.assertEqual(float(r["arc_left_m"]),ends[t]["arc_m"])
            self.assertEqual(float(r["lambda_tangent_left"]),ends[p]["equilibrium_tangent"]["lambda_tangent"])
            if r["next_accepted_trial"]:
                end=ends[int(r["next_accepted_trial"])]
                self.assertEqual(float(r["lambda_tangent_right"]),end["equilibrium_tangent"]["lambda_tangent"])
                self.assertEqual(float(r["next_accepted_width_m"]),float(r["attempted_width_m"])/2)
        self.assertEqual(read(OUT/"nc/summary.json")["global_attempts_added"],0)


if __name__=="__main__":
    unittest.main(verbosity=2)
