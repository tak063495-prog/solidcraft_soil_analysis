"""Verify p22 against its archived parents without starting a trajectory."""
import csv
import gzip
import unittest

import numpy as np

from material import OUT, P20, P21, read


class Evidence(unittest.TestCase):
    def test_history_axes(self):
        r=read(OUT/"c02/summary.json")
        x,y,both=(r["negative_axes"][k] for k in ("x","y","xy"))
        self.assertAlmostEqual(sum(t["mean_marginal_increment_nm"] for t in (x,y)),
                               both["image_nm"]-r["negative_center_nm"],places=12)
        base=read(P21/"c02/both/minus.json")["steps"][-1]
        self.assertAlmostEqual(both["image_nm"],base["inverse_test"]["ball_image_upper_m"]*1e9,places=11)
        with np.load(P21/"c02/both/minus-833-pair.npz") as p, np.load(OUT/"c02/minus-833-supports.npz") as a:
            np.testing.assert_allclose(a["mid"].sum(0),p["mid_action_m"],rtol=1e-10,atol=1e-20)
            self.assertAlmostEqual(both["positive_center_ray_support_nm"],p["center_direction_support_m"]*1e9)

    def test_positive_center(self):
        data=read(OUT/"c02/summary.json")
        pos=data["positive_center"]
        components=("center_action_nm","nominal_remainder_nm","roundoff_nm","contraction_times_radius_nm")
        self.assertAlmostEqual(sum(pos[k] for k in components),pos["image_nm"],places=12)
        self.assertAlmostEqual(pos["image_nm"]-pos["excess_nm"],10)
        self.assertEqual(data["full_history_relative_upper"],{"minus":None,"plus":None})
        self.assertGreater(pos["history_image_nm"],pos["image_nm"])

    def test_return_origins(self):
        doc=read(OUT/"c01/original/origins.json")
        prior=read(P21/"c01/original/return-summary.json")
        with gzip.open(OUT/"c01/original/return-intervals.csv.gz","rt") as stream:
            rows=list(csv.DictReader(stream))
        for k,v in doc.items():
            field,grid=k.split("/")
            archived=prior["fields"][field]["trial_ends" if grid=="trial" else "including_half_ends"]
            rr=[r for r in rows if (r["field"],r["grid"])==(field,grid)]
            self.assertEqual(len(rr),archived["endpoints"])
            self.assertEqual(sum(v["entry_and_later_counts"]),archived["opposing_point_ends"])
            self.assertEqual(v["first_new"]["0"],0.19140625)
            self.assertAlmostEqual(sum(v["entry_and_later_negative_sum_m2"]),archived["negative_sum_m2"],delta=1e-28)
            for r in rr:
                f=lambda k:float(r[k])
                observed=f("entry_cohort_dot_m2")+f("later_cohort_dot_m2")
                self.assertAlmostEqual(observed,f("entry_value_on_negative_m2")+f("change_since_entry_on_negative_m2"),delta=1e-29)
                self.assertAlmostEqual(observed,sum(f(k) for k in ("first_negative_dot_m2","reentered_dot_m2",
                                                                  "negative_at_both_ends_dot_m2")),delta=1e-29)

    def test_forecast(self):
        summaries=read(OUT/"c01/original/residual-summary.json")
        self.assertEqual([r["attempt"] for r in summaries],[626,627,628,629,630,632])
        prior={r["attempt"]:r for r in read(P21/"c01/original/forecast-score.json")["trials"]}
        with gzip.open(OUT/"c01/original/forecast-residuals.csv.gz","rt") as f:
            rows=list(csv.DictReader(f))
        for r in summaries:
            n=r["attempt"]
            ref=prior[n]
            self.assertEqual([r["accepted"],r["predicted"],r["actual"]],
                             [ref["accepted"],ref["tangent_points"],ref["actual_points"]])
            self.assertEqual(r["predicted_geometry_native_partition_points"],ref["actual_points"])
            self.assertEqual(r["measured_geometry_forecast_partition_points"],ref["tangent_points"])
            self.assertFalse(r["branch_discrepancies"])
            rr=[p for p in rows if int(p["attempt"])==n]
            self.assertEqual([int(p["point"]) for p in rr],list(range(32)))
            for new,old in (("predicted_ratio","tangent_ratio"),("actual_ratio","actual_ratio")):
                np.testing.assert_array_equal([float(p[new]) for p in rr],ref[old])

    def test_rotation(self):
        rows=read(OUT/"c01/alternate/paired-material-intervals.json")
        ref=read(P21/"c01/alternate/capacity-slip.json")
        self.assertEqual(len(ref),8)
        for r in ref:
            rr=[s for s in rows if all(s[k]==r[k] for k in ("route","field","point"))]
            self.assertGreater(len(rr),1)
            self.assertEqual(r["interval"],[rr[0]["left"],rr[-1]["right"]])
            self.assertEqual([s["right"] for s in rr[:-1]],[s["left"] for s in rr[1:]])
            tol=max(abs(w) for w in r["weight_by_pair"])*1e-12
            for k,parts in (("jump_rotation",["weighted_jump"]),("slip_rotation",["weighted_flow","weighted_scalar"])):
                np.testing.assert_allclose(sum(s[p] for p in parts for s in rr),r["magnitude_contributions"][k],
                                           rtol=2e-7,atol=tol)
            for s in rr:
                self.assertAlmostEqual(sum(s["by_level_including_scalar"]),s["net_rotation"]+s["weighted_scalar"],delta=tol)

    def test_nc(self):
        audit=read(OUT/"nc/input-audit.json")
        self.assertEqual((audit["cumulative"],audit["global_trials_added"],audit["material_only_replays"]),(2000,0,0))
        self.assertEqual((audit["rtol"],audit["atol"]),(5e-9,1e-14))
        self.assertEqual(len(audit["stops"]),10)
        for r in audit["stops"]:
            self.assertFalse(r["matching_saved_final_states"])
            self.assertIsNone(r["multiplier_rejected"])
            self.assertEqual(r["rejected_width_mm"],2*r["accepted_half_width_mm"])

    def test_trial_budgets(self):
        audit=read(OUT/"checks/replay.json")
        self.assertEqual(len(audit["routes"]),7)
        for name,r in audit["routes"].items():
            self.assertEqual(r["trace_sha256"],read(P21/f"checks/{name}-audit.json")["trace_sha256"])
            self.assertLessEqual(max(r["charges"].values()),1787)
        self.assertEqual(audit["routes"]["original-1024"]["charges"],read(P20/"c01/original/comparison.json")["charges"])


if __name__=="__main__":
    unittest.main(verbosity=2)
