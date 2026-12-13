"""Compare a combined replay with an uninterrupted slope section history."""

import csv
import shutil
import sys
import unittest
from pathlib import Path
from unittest.mock import patch

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "scripts"))
import slope_combine as join
import slope_points
import test_section as fixture
from slope_csv import load
from slope_section import collect, write_view


class Combine(unittest.TestCase):
    def setUp(self):
        f = fixture.Snapshot()
        f.setUp()
        self.addCleanup(f.doCleanups)
        self.f = f
        self.parts = [f.root / "first", f.root / "later"]
        for i, (folder, slot) in enumerate(zip(self.parts, (f.a, f.b), strict=True), 1):
            write_view(folder, collect(f.mesh, [slot]))
            shutil.copytree(slot, folder / f"generation-{i}")

    def test_export_peaks_reads_each_generation_once_and_matches_independent_csv(self):
        f = self.f
        with patch.object(join, "read_snapshot", wraps=join.read_snapshot) as read:
            join.export(f.mesh, self.parts, f.out, peaks=True)
            self.assertEqual(read.call_count, 2)
        actual = f.out / "peaks.csv"
        reference = f.root / "separate.csv"
        slope_points.export(f.mesh, f.out, reference, sources=self.parts)
        self.assertEqual(actual.read_bytes(), reference.read_bytes())
        with patch.object(join, "read_snapshot", wraps=join.read_snapshot) as read:
            join.export(f.mesh, self.parts, f.out, peaks=True, check=True)
            self.assertEqual(read.call_count, 2)
        actual.write_bytes(b"edited\n")
        with self.assertRaisesRegex(ValueError, "CSV differs"):
            join.export(f.mesh, self.parts, f.out, peaks=True, check=True)
        self.assertEqual(actual.read_bytes(), b"edited\n")

    def test_optional_peaks_and_limited_generations(self):
        f = self.f
        join.export(f.mesh, self.parts, f.out, through=1, peaks=True)
        slope_points.export(
            f.mesh, f.out, f.out / "peaks.csv", sources=self.parts, check=True
        )
        with patch.object(join.tempfile, "TemporaryFile", side_effect=AssertionError):
            join.export(f.mesh, self.parts, f.out, through=1, check=True)

    def test_recompute_across_boundary_and_at_same_points(self):
        f = self.f
        source = load(self.parts[1])["frames"][0]["summary"]
        self.assertEqual(source["from_progress"], 0)
        self.assertEqual(source["growth_points"], 2)
        self.assertEqual(join.export(f.mesh, self.parts[::-1], f.out), 2)
        expected = collect(f.mesh, [f.a, f.b])
        self.assertEqual(load(f.out), expected)
        frame = expected["frames"][1]["summary"]
        self.assertEqual(frame["from_progress"], 0.25)
        self.assertEqual(frame["growth_points"], 1)
        self.assertEqual(join.export(f.mesh, self.parts, f.out, check=True), 2)
        path = f.out / "peaks.csv"
        self.assertEqual(
            slope_points.export(f.mesh, f.out, path, sources=self.parts), 4
        )
        self.assertEqual(
            slope_points.export(
                f.mesh, f.out, path, sources=self.parts[::-1], check=True
            ),
            4,
        )
        with path.open(newline="") as src:
            tail = list(csv.DictReader(src))[-1]
        self.assertEqual(tail["point"], "4")
        self.assertEqual(float(tail["growth_microstrain_per_pct"]), 0.0)
        for roots in (self.parts[:1], self.parts * 2):
            with self.assertRaisesRegex(ValueError, "missing or duplicate"):
                slope_points.export(f.mesh, f.out, path, sources=roots, check=True)

    def test_recorded_growth_after_join(self):
        folder = fixture.HERE / "through-95"
        frames = load(folder)["frames"]
        self.assertEqual(frames[:4], load(fixture.HERE / "through-90")["frames"])
        self.assertEqual(
            [f["summary"]["generation"] for f in frames], [29, 33, 46, 59, 62, 65]
        )
        with (folder / "peaks.csv").open(encoding="ascii", newline="") as stream:
            records = list(csv.DictReader(stream))
        self.assertEqual(len(records), 24)
        rows = [r for r in records if r["point"] == "60072"]
        self.assertEqual(len(rows), 6)
        previous = progress = 0.0
        for row, frame in zip(rows, frames, strict=True):
            s = frame["summary"]
            strain = float(row["eq_plastic_microstrain"])
            self.assertEqual(int(row["generation"]), s["generation"])
            self.assertEqual(float(row["from_progress"]), progress)
            self.assertAlmostEqual(
                float(row["growth_microstrain_per_pct"]),
                (strain - previous) / (100 * (s["progress"] - progress)),
            )
            previous, progress = strain, s["progress"]
        self.assertEqual([r["growth_peak"] for r in rows[-2:]], ["1", "1"])
        self.assertEqual([r["peak"] for r in rows[-2:]], ["0", "1"])
        self.assertEqual(frames[-1]["summary"]["accepted"], 520)
        self.assertAlmostEqual(previous, 2760.532342434005)

    def test_interleaved_generations(self):
        f = self.f
        c = f.root / "c"
        c.mkdir()
        fixture.save(c / "job.json", f.job)
        third = f.runs[1]
        third["geostatic"]["progress"] = third["last_committed"]["stage_progress"] = (
            0.75
        )
        third["geostatic"]["attempts"].append(fixture.trial(3))
        third["last_committed"]["material_states"][4]["equivalent_plastic_strain"] = (
            0.003
        )
        f.write_slot(c, third, 3)
        odd = f.root / "odd"
        write_view(odd, collect(f.mesh, [f.a, c]))
        shutil.copytree(f.a, odd / "generation-1")
        shutil.copytree(c, odd / "generation-3")
        joined = join.combine(f.mesh, [self.parts[1], odd])
        self.assertEqual(joined, collect(f.mesh, [f.a, f.b, c]))
        self.assertEqual(joined["frames"][2]["summary"]["growth_points"], 1)

    def test_through_and_no_overwrite(self):
        f = self.f
        self.assertEqual(join.export(f.mesh, self.parts, f.out, through=1), 1)
        self.assertEqual(load(f.out), load(self.parts[0]))
        with self.assertRaisesRegex(ValueError, "different combined"):
            join.export(f.mesh, self.parts, f.out, check=True)
        self.assertEqual(
            join.export(f.mesh, self.parts, f.out, check=True, through=1), 1
        )
        for path in [f.out, self.parts[0] / "result"]:
            with self.assertRaises(ValueError):
                join.export(f.mesh, self.parts, path)
        with self.assertRaisesRegex(ValueError, "missing requested"):
            join.combine(f.mesh, self.parts, through=3)
        with self.assertRaisesRegex(ValueError, "duplicate generation"):
            join.combine(f.mesh, self.parts * 2)

    def test_input_values_verified_even_when_growth_is_recomputed(self):
        f = self.f
        bad = f.root / "bad"
        data = load(self.parts[1])
        data["frames"][0]["summary"]["growth_points"] = 1
        write_view(bad, data)
        shutil.copytree(f.b, bad / "generation-2")
        with self.assertRaisesRegex(ValueError, "different reconstructed"):
            join.export(f.mesh, [self.parts[0], bad], f.out)
        self.assertFalse(f.out.exists())

    def test_reject_incompatible_or_corrupt_source(self):
        f = self.f
        bad = f.root / "other"
        data = load(self.parts[1])
        data["info"]["job_id"] = "b" * 64
        write_view(bad, data)
        with self.assertRaisesRegex(ValueError, "different job"):
            join.combine(f.mesh, [self.parts[0], bad])
        with (self.parts[1] / "generation-2" / "recovery-checkpoint-0.json").open(
            "ab"
        ) as src:
            src.write(b" ")
        with self.assertRaisesRegex(ValueError, "digest"):
            join.export(f.mesh, self.parts, f.out)
        self.assertFalse(f.out.exists())


if __name__ == "__main__":
    unittest.main()
