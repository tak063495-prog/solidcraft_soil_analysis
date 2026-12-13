"""Check CSV columns, identifiers and archived section integrity."""

import csv
import json
import sys
import unittest
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "scripts"))
import slope_csv
import test_section as fixture
from slope_section import collect, render


class History(unittest.TestCase):
    def setUp(self):
        f = fixture.Snapshot()
        f.setUp()
        self.addCleanup(f.doCleanups)
        self.data = collect(f.mesh, [f.a, f.b])
        self.out = f.out
        self.out.mkdir()
        self.csv = f.root / "data.csv"
        self.save()

    def save(self):
        data = self.data
        (self.out / "index.html").write_text(render(data), encoding="utf8")
        summary = {**data["info"], "snapshots": [v["summary"] for v in data["frames"]]}
        summary.update(
            milestones=[
                {"generation": 1, "progress": 0.25, "targets_percent": [20, 25]},
                {"generation": 2, "progress": 0.5, "targets_percent": [40]},
            ],
            pending_percent=[75],
        )
        fixture.save(self.out / "snapshots.json", summary)

    def test_element_and_node_values(self):
        self.assertEqual(slope_csv.export(self.out, self.csv), 2)
        with self.csv.open(encoding="ascii", newline="") as stream:
            a, b = list(csv.DictReader(stream))
        self.assertEqual(a["element"], "0")
        self.assertEqual(a["node3"], "")
        self.assertEqual(a["nonelastic_points"], "1")
        self.assertEqual(float(a["max_eq_plastic_microstrain"]), 1500)
        self.assertEqual(float(b["max_eq_plastic_microstrain"]), 2000)
        self.assertEqual(float(b["max_growth_microstrain_per_pct"]), 40)
        self.assertAlmostEqual(float(b["mean_effective_compression_kpa"]), 2)
        self.assertEqual(slope_csv.export(self.out, self.csv, check=True, ids=[0]), 2)
        other = self.out / "nodes.csv"
        self.assertEqual(slope_csv.export(self.out, other, nodes=True, ids=[7]), 2)
        with other.open(encoding="ascii", newline="") as stream:
            a, b = list(csv.DictReader(stream))
        self.assertEqual(int(a["node"]), 7)
        self.assertEqual(float(a["uz_mm"]), -4)
        self.assertEqual(float(b["norm_xz_mm"]), 8)
        self.assertEqual(float(b["from_progress"]), 0.25)

    def test_invalid_filter_and_no_clobber(self):
        for nodes, ids in [(False, [1]), (False, [0, 0]), (True, [0]), (True, [])]:
            with self.assertRaisesRegex(ValueError, "section ID"):
                slope_csv.export(self.out, self.csv, nodes=nodes, ids=ids)
            self.assertFalse(self.csv.exists())
        self.csv.write_bytes(b"other")
        with self.assertRaises(FileExistsError):
            slope_csv.export(self.out, self.csv)
        with self.assertRaisesRegex(ValueError, "CSV differs"):
            slope_csv.export(self.out, self.csv, check=True)
        self.assertEqual(self.csv.read_bytes(), b"other")

    def test_inconsistent_views(self):
        pointer = self.out / "snapshots.json"
        for field, bad in (("nodes", 4), ("pending_percent", [30]), ("milestones", [])):
            data = json.loads(pointer.read_bytes())
            data[field] = bad
            fixture.save(pointer, data)
            with self.assertRaises(ValueError):
                slope_csv.load(self.out)
            self.save()
        f = self.data["frames"][-1]
        for row, i, value in [
            (f["fields"][0], 0, 1.0),
            (f["fields"][0], 2, 5),
            (f["vectors"][0], 0, "text"),
            (self.data["view"]["polygons"][0], 0, -1),
            (f["summary"], "from_progress", 0.0),
        ]:
            old = row[i]
            row[i] = value
            self.save()
            with self.assertRaises(ValueError):
                slope_csv.load(self.out)
            row[i] = old
        self.save()
        with (self.out / "index.html").open("a", encoding="utf8") as f:
            f.write("changed")
        with self.assertRaisesRegex(ValueError, "changed"):
            slope_csv.load(self.out)

    def test_archives(self):
        for folder in [fixture.HERE, *fixture.HERE.iterdir()]:
            if not (folder / "snapshots.json").is_file():
                continue
            with self.subTest(folder=folder):
                data = slope_csv.load(folder)
                for nodes, k in [(False, "elements"), (True, "midpoint_nodes")]:
                    rows = slope_csv.rows(data, nodes)
                    names = next(rows)
                    count = 0
                    for r in rows:
                        self.assertEqual(len(r), len(names))
                        count += 1
                    self.assertEqual(count, len(data["frames"]) * data["info"][k])

    def test_four_accepted_sections(self):
        here = fixture.HERE
        earlier = slope_csv.load(here / "through-80")
        latest = slope_csv.load(here / "through-90")
        self.assertEqual(latest["info"], earlier["info"])
        self.assertEqual(latest["view"], earlier["view"])
        self.assertEqual(latest["frames"][:-1], earlier["frames"])
        self.assertEqual(
            latest["info"]["job_id"],
            "2027199ed59cdfdc2b3648ac3b7f1024e65f91e1a72f0d5adfd6cd34f6c6647d",
        )
        partial, last = [f["summary"] for f in latest["frames"][-2:]]
        self.assertEqual(
            last["sha256"],
            "eb789341fa26e967d8e00a029cb9e87e786d5c2a81d82b3a8890b9e1fd386991",
        )
        self.assertEqual(last["generation"], 59)
        self.assertEqual(last["progress"], 0.9052734375)
        self.assertEqual((last["accepted"], last["rejected"]), (472, 5))
        self.assertEqual(last["accepted_newton"] - partial["accepted_newton"], 1049)
        self.assertEqual(
            last["accepted_linear_iterations"] - partial["accepted_linear_iterations"],
            769407,
        )
        self.assertLessEqual(last["residual"], 1e-8)
        self.assertEqual(partial["growth"]["point"], 58641)
        self.assertEqual(last["peak"]["point"], 58641)
        self.assertEqual(last["growth"]["point"], 59345)
        self.assertAlmostEqual(last["growth"]["value"] * 1e6, 84.2202387, places=6)
        self.assertAlmostEqual(last["peak"]["value"] * 1e6, 1868.4305105, places=6)
        self.assertAlmostEqual(last["displacement"]["norm_mm"], 8.50710215)
        self.assertEqual(
            sum(1 for _ in slope_csv.rows(latest, ids=[2171, 2197, 2201])), 13
        )


if __name__ == "__main__":
    unittest.main()
