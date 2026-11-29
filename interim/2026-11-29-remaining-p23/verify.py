"""Check the archived six diagnostics without a nonlinear trial."""
from destination import OUT
import csv
import gzip
import json
from pathlib import Path
import sys
import unittest

import numpy as np

HERE = Path(__file__).resolve().parent
P21 = HERE.with_name("2026-11-29-remaining-p21")
P22 = HERE.with_name("2026-11-29-remaining-p22")


def read(path):
    return json.loads(path.read_text())


def table(path):
    with gzip.open(path,"rt") as f:
        return list(csv.DictReader(f))


class Evidence(unittest.TestCase):
    def test_negative_cohort(self):
        summary = read(OUT/"c02/minus-833.json")
        rows = table(OUT/"c02/minus-833-leaves.csv.gz")
        xs = np.array([float(r["x_before_m"]) for r in rows])
        n = summary["selected"]
        self.assertTrue(np.all(xs[:-1]>=xs[1:]))
        self.assertTrue(xs[:n-1].sum()<xs.sum()/2<=xs[:n].sum())
        self.assertEqual([r["selected"]=="True" for r in rows], [True]*n+[False]*(len(rows)-n))
        for field in ("before","after"):
            self.assertAlmostEqual(sum(float(r[f"xy_{field}_m"]) for r in rows)*1e9,
                                   summary[field]["directional_nm"], places=10)
        p22 = read(P22/"c02/summary.json")["negative_axes"]
        self.assertAlmostEqual(summary["before"]["image_nm"],p22["xy"]["image_nm"],places=10)
        self.assertAlmostEqual(xs.sum()*1e9,p22["x"]["positive_center_ray_support_nm"],places=10)
        self.assertAlmostEqual(summary["after"]["image_nm"]-summary["before"]["image_nm"],summary["change_nm"])
        self.assertIsNone(summary["full_history_relative_upper"])

    def test_negative_recertification(self):
        cert = read(OUT/"c02/minus-recertification.json")
        prior = read(P21/"c02/both/minus.json")
        self.assertEqual(cert["steps"][:3],prior["steps"][:3])
        a,b = cert["steps"][-2:]
        self.assertEqual((a["step"],a["included"],b["step"],b["included"]),(833,True,834,False))
        self.assertEqual(a["certified_radius_m"],b["previous_radius_m"])
        self.assertEqual((cert["consecutive"],cert["total"],cert["threshold"]),(833,4156,.001))
        self.assertIsNone(cert["full_history_relative_upper"])
        self.assertAlmostEqual(a["inverse_test"]["ball_image_upper_m"]*1e9,
                              read(OUT/"c02/minus-833.json")["after"]["image_nm"], places=11)
        for step in (833,834):
            with np.load(OUT/f"c02/recert-minus-{step}-history.npz") as data:
                self.assertEqual("out_enclosed_kpa" in data,step==833)

    def test_positive_bounds(self):
        before = read(P22/"c02/summary.json")["positive_center"]
        for n in (256,1024):
            s = read(OUT/f"c02/plus-834-{n}.json")
            rows = table(OUT/f"c02/plus-834-{n}-nominal.csv.gz")
            self.assertEqual(len(rows),s["selected"])
            delta = sum(float(r["after_m"])-float(r["before_m"]) for r in rows)
            self.assertAlmostEqual(before["nominal_remainder_nm"]+1e9*(1+1e-9)*delta,
                                   s["nominal_remainder_nm"], places=9)
            self.assertAlmostEqual(s["combined_center_nm"],s["center_action_nm"]+s["roundoff_nm"]
                                   +s["nominal_remainder_nm"]+10*s["new_contraction"],places=11)
            self.assertGreater(s["history_image_nm"],10)
            self.assertIsNone(s["full_history_relative_upper"])
        tangent = table(OUT/"c02/plus-834-tangent.csv.gz")
        self.assertAlmostEqual(sum(float(r["after"]) for r in tangent)*(1+1e-9)+s["base_inverse_defect"],
                               s["new_contraction"], places=12)
        self.assertLess(s["combined_center_nm"],10)

    def test_return_crossings(self):
        rows = read(OUT/"c01/original/first-negative.json")
        self.assertEqual(len(rows),22)
        for r in rows:
            old,new = (np.array(r[k]) for k in ("gap_before_m","gap_after_m"))
            self.assertGreaterEqual(old[0]@old[1],0)
            self.assertLess(new[0]@new[1],0)
            np.testing.assert_allclose(new[0]@new[1]-old[0]@old[1],sum(r["symmetric_change_m2"]),atol=1e-32)
        cases = [r for r in rows if min(r["update_only_256_512_m2"],r["update_only_512_1024_m2"])>=0]
        self.assertEqual([(r["field"],r["point"]) for r in cases],[("plastic_slip",10)]*2)

    def test_band9(self):
        doc = read(OUT/"c01/original/band9-score.json")
        ref = read(P21/"c01/original/forecast-score.json")["trials"]
        with gzip.open(OUT/"c01/original/pretrial-input-forecasts.jsonl.gz","rt") as f:
            forecasts = list(map(json.loads,f))
        self.assertEqual(len(forecasts),101)
        for r,a,b in zip(forecasts,ref,doc["results"],strict=True):
            self.assertEqual(r["attempt"],a["attempt"])
            self.assertEqual(b["observed"],a["actual_points"])
            self.assertEqual(b["predicted"],np.flatnonzero(np.array(r["ratios"])>1).tolist())
            self.assertTrue(all(n>=8 for n in r["coarse_partitions"]))
        self.assertEqual([(r["attempt"],r["missing"]) for r in doc["results"] if r["missing"]],
                         [(648,[0]),(651,[0])])
        self.assertEqual((doc["trial_false_negative"],doc["trial_false_positive"],doc["extra_points"]),([],[],0))
        self.assertEqual((doc["exact_points"],doc["rejected_exact"],doc["nonlinear_trials_added"]),(99,13,0))
        self.assertLessEqual(max(doc["prior_charges"].values()),1787)

    def test_velocity(self):
        sys.path.insert(0,str(HERE.with_name("2026-11-28-remaining-p16")))
        from attribution import operators
        op,_ = operators()
        rows = read(OUT/"c01/alternate/velocity.json")
        self.assertEqual(len(rows),4)
        for r in rows:
            with gzip.open(OUT/f"c01/alternate/{r['route']}-equilibria.json.gz","rt") as f:
                states={v["progress"]:v for v in json.load(f)}
            t = r["halves"]
            p = r["point"]
            proj = np.eye(3)-np.outer(op.system.normal[p],op.system.normal[p])
            u = np.array([states[x]["u"] for x in t]).reshape(3,-1)
            velocities = np.diff(u,axis=0)@op.system.c[p].T@proj/np.diff(t)[:,None]
            np.testing.assert_allclose(velocities,r["tangential_jump_velocity_m"],rtol=1e-11,atol=2e-14)
            np.testing.assert_allclose(np.sum(r["node_vectors_m"],axis=0),r["velocity_change_m"],atol=4e-14)
            for f in r["fields"]:
                self.assertAlmostEqual(f["N1024_jump_change"]+f["other_levels_jump_change"],
                    f["weighted_jump_after"]-f["weighted_jump_before"],delta=1e-26)
        for route in ("outer","middle"):
            audit = read(OUT/f"checks/{route}-audit.json")
            self.assertEqual(audit["trace_sha256"],read(P22/f"checks/{route}-1024-audit.json")["trace_sha256"])

    def test_nc(self):
        s = read(OUT/"nc/recovery.json")
        original = read(P22/"nc/input-audit.json")
        self.assertEqual({(r["trial"],r["parent_hash"]) for r in s["stops"]},
                         {(r["trial"],r["parent_hash"]) for r in original["stops"]})
        self.assertEqual(len(s["stops"]),10)
        self.assertFalse({r["hash"] for r in s["checkpoint_headers"]}&{r["parent_hash"] for r in s["stops"]})
        self.assertEqual((s["global_trials_added"],s["material_trials_added"],s["cumulative"]),(0,0,2000))
        self.assertEqual((s["rtol"],s["atol"]),(5e-9,1e-14))


if __name__ == "__main__":
    unittest.main(verbosity=2)
