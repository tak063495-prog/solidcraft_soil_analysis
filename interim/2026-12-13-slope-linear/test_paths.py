import copy
import gzip
import hashlib
import json
import tempfile
import unittest
from pathlib import Path

from paths import (
    EVIDENCE,
    LABELS,
    RECHECK_LABELS,
    RESTART_LABELS,
    RETAIN_LABELS,
    SECANT_LABELS,
    archive,
    baseline,
    collect,
    compare,
    compress,
    html,
    monitor,
    progress,
    shared_points,
    totals,
)


class PairedPathsTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.page = (EVIDENCE / "index.html").read_bytes()
        script = cls.page.split(b'<script type="application/json" id="data">')[1].split(
            b"</script>"
        )[0]
        cls.data = json.loads(script)

    def test_every_progress_event_reproduces_the_printed_rows(self):
        self.verify_traces(EVIDENCE, self.page, self.data, LABELS)

    def test_recheck_crosses_last_shared_load_in_the_continuous_job(self):
        root = EVIDENCE.with_name("recheck-passage")
        page = (root / "index.html").read_bytes()
        data = json.loads(page.split(b'id="data">')[1].split(b"</script>")[0])
        self.verify_traces(root, page, data, RECHECK_LABELS)
        left, right = data["paths"]
        shared = shared_points(data["paths"], detail=True)
        self.assertEqual(shared, data["shared"])
        self.assertEqual(shared[-1]["load"], 4016 / 4096)
        self.assertEqual(shared[-1]["left"]["accepted"], 85)
        self.assertEqual(shared[-1]["right"]["accepted"], 149)
        self.assertEqual(right["state"], "failed")
        self.assertEqual(right["last"], 4016 / 4096)
        self.assertEqual(right["rows"][-1]["to"], 4017 / 4096)
        self.assertEqual(right["rows"][-1]["tag"], "gmres")
        accepted = [r for r in left["rows"] if r["tag"] == "ok"]
        self.assertEqual(len(accepted), 86)
        step = accepted[-1]
        self.assertEqual(step["from"], right["last"])
        self.assertEqual(step["to"], 4032 / 4096)
        self.assertEqual(step["reason"], "converged_material_force")
        self.assertEqual(len(step["linear"]), 20)
        self.assertEqual(sum(step["linear"]), 11315)
        self.assertLess(step["force"][-1], 1e-9)
        self.assertLess(left["saved"]["progress"], left["last"])

    def test_rechecked_proposals_and_rejected_work_are_separate(self):
        root = EVIDENCE.with_name("recheck-43")
        page = (root / "index.html").read_bytes()
        data = json.loads(page.split(b'id="data">')[1].split(b"</script>")[0])
        self.assertEqual(data["schema"], "griffiths-recheck-paths/1")
        self.verify_traces(root, page, data, RECHECK_LABELS)
        shared = shared_points(data["paths"], detail=True)
        self.assertEqual(shared, data["shared"])
        last = shared[-1]
        self.assertEqual(last["load"], 0.4375)
        self.assertEqual(
            [last[key]["total"] for key in ("left", "right")], [7390, 8818]
        )
        self.assertEqual(last["left"]["steps"], 4)
        self.assertEqual(last["left"]["retained"], 5)
        self.assertNotIn("steps", last["right"])
        self.assertEqual(data["paths"][0]["rows"][-1]["tag"], "open")
        with self.assertRaisesRegex(ValueError, "unknown repartition"):
            totals(data["paths"][0]["rows"], markers=True)
        with self.assertRaisesRegex(ValueError, "only one"):
            collect([], restart=True, recheck=True)
        bad = copy.deepcopy(data["paths"])
        bad[0]["rows"][14]["changes"][0][1] = "unverified"
        with self.assertRaisesRegex(ValueError, "unknown repartition"):
            shared_points(bad, detail=True)

    def test_restart_basis_compares_same_build_at_shared_loads(self):
        root = EVIDENCE.with_name("restart-43")
        page = (root / "index.html").read_bytes()
        data = json.loads(page.split(b'id="data">')[1].split(b"</script>")[0])
        self.assertEqual(data["schema"], "griffiths-restart-paths/1")
        self.verify_traces(root, page, data, RESTART_LABELS)
        shared = shared_points(data["paths"], detail=True)
        self.assertEqual(shared, data["shared"])
        self.assertEqual(shared[13]["load"], 0.4375)
        self.assertEqual(
            [shared[13][side]["total"] for side in ("left", "right")],
            [8818, 12036],
        )
        for path, iterations in zip(data["paths"], (14337, 18744), strict=True):
            trial = path["rows"][14]
            self.assertEqual((trial["to"], trial["tag"]), (0.46875, "newton"))
            self.assertEqual(sum(trial["linear"]), iterations)
        self.assertTrue(all("retained" in shared[13][key] for key in ("left", "right")))
        self.assertEqual(
            len({p["identity"]["solver_binary_sha256"] for p in data["paths"]}), 1
        )
        with self.assertRaisesRegex(ValueError, "only one"):
            collect([], restart=True, retain=True)

    def test_recheck_oversized_trial_is_rejected_and_both_halves_recover(self):
        root = EVIDENCE.with_name("recheck-46875")
        page = (root / "index.html").read_bytes()
        data = json.loads(page.split(b'id="data">')[1].split(b"</script>")[0])
        self.verify_traces(root, page, data, RECHECK_LABELS)
        shared = shared_points(data["paths"], detail=True)
        self.assertEqual(shared, data["shared"])
        before, after = shared[13], shared[15]
        self.assertEqual([before["load"], after["load"]], [0.4375, 0.46875])
        for side, path, limit, peak, work in zip(
            ("left", "right"),
            data["paths"],
            ("lineSearch", "newton"),
            (3510, 16),
            (23541, 29183),
            strict=True,
        ):
            attempt, a, b = path["rows"][14:17]
            self.assertEqual([attempt["tag"], a["tag"], b["tag"]], [limit, "ok", "ok"])
            self.assertEqual(max(attempt["parts"]), peak)
            self.assertEqual([max(a["parts"]), max(b["parts"])], [4, 4])
            self.assertEqual(after[side]["total"], work)
            self.assertEqual(after[side]["rejected_work"], sum(attempt["linear"]))
        self.assertEqual(after["left"]["steps"] - before["left"]["steps"], 2)
        self.assertEqual(shared[16]["load"], 0.4765625)
        self.assertEqual(
            [shared[16][k]["accepted"] for k in ("left", "right")], [17, 18]
        )

    def verify_traces(self, root, page, data, labels):
        self.assertEqual(page, html(data))
        for label, path in zip(labels, data["paths"], strict=True):
            self.assertEqual(path["label"], label)
            self.assertTrue(path["saved"]["verified"])
            manifest = json.loads((root / (label + "-job.json")).read_bytes())
            self.assertEqual(path["job"], manifest["job_id"])
            self.assertEqual(path["identity"], manifest["binding"]["identity"])
            raw = gzip.decompress((root / (label + ".jsonl.gz")).read_bytes())
            self.assertEqual(hashlib.sha256(raw).hexdigest(), path["trace"]["sha256"])
            with tempfile.TemporaryDirectory() as folder:
                directory = Path(folder)
                (directory / "progress.jsonl").write_bytes(raw)
                status = {
                    "job_id": path["job"],
                    "progress_events": path["trace"]["events"],
                    "last_progress": json.loads(raw.splitlines()[-1])["progress"],
                }
                trace = {}
                fresh = progress.rows(
                    progress.diag.job_events(directory, status, trace), False
                )
            self.assertEqual(trace, path["trace"])
            self.assertEqual([compress(r) for r in fresh], path["rows"])
            points = totals(path["rows"])
            self.assertEqual(max(points), path["last"])
            self.assertEqual(
                points[path["saved"]["progress"]]["accepted"], path["saved"]["accepted"]
            )

    def test_same_load_restart_180_and_60(self):
        root = EVIDENCE.with_name("r180-paths")
        page = (root / "index.html").read_bytes()
        data = json.loads(page.split(b'id="data">')[1].split(b"</script>")[0])
        self.assertEqual(data["schema"], "griffiths-secant-paths/1")
        self.verify_traces(root, page, data, SECANT_LABELS)
        shared = shared_points(data["paths"], detail=True)
        self.assertEqual(shared, data["shared"])
        self.assertEqual(len(shared), 131)
        self.assertEqual(shared[-1]["load"], 0.90625)
        self.assertEqual(data["paths"][0]["rows"][-1]["tag"], "open")
        self.assertEqual(data["paths"][1]["rows"][-1]["tag"], "gmres")
        previous, latest = [shared[i - 1] for i in (80, 128)]
        self.assertEqual((previous["load"], latest["load"]), (0.806640625, 0.900390625))
        for side, total, lost, solves, steps, work in (
            ("left", 496285, 84661, 140, 48, 112166),
            ("right", 2581312, 30728, 20, 96, 709440),
        ):
            row = latest[side]
            self.assertEqual(row["total"], total)
            self.assertEqual(row["rejected_work"], lost)
            self.assertEqual(row["rejected_solves"], solves)
            self.assertEqual(row["accepted"] - previous[side]["accepted"], steps)
            self.assertEqual(row["total"] - previous[side]["total"], work)
        self.assertEqual(latest["left"]["zero_updates"], 10)
        self.assertEqual(latest["right"]["zero_updates"], 0)
        self.assertEqual(latest["left"]["accepted_solves"], 807)
        self.assertEqual(latest["right"]["accepted_solves"], 4055)

    def test_zero_corrections_and_failed_solve_costs(self):
        rows = [
            {"from": 0, "to": 0.5, "tag": "gmres", "linear": [70], "limit": 3000},
            {"from": 0, "to": 0.25, "tag": "ok", "linear": []},
            {"from": 0.25, "to": 0.5, "tag": "open", "linear": [550]},
        ]
        values = totals(rows, detail=True)[0.25]
        self.assertEqual(values["rejected_solves"], 2)
        self.assertEqual(values["accepted_solves"], 0)
        self.assertEqual(values["zero_updates"], 1)
        self.assertEqual(values["total"], 3070)

    def test_retention_prefix_includes_the_cutback_only_after_acceptance(self):
        root = EVIDENCE.with_name("retain-paths")
        page = (root / "index.html").read_bytes()
        data = json.loads(page.split(b'id="data">')[1].split(b"</script>")[0])
        self.assertEqual(data["schema"], "griffiths-retain-paths/1")
        self.verify_traces(root, page, data, RETAIN_LABELS)
        shared = shared_points(data["paths"], detail=True)
        self.assertEqual(shared, data["shared"])
        self.assertEqual(len(shared), 15)
        self.assertEqual(shared[-2]["load"], 0.4375)
        self.assertEqual(shared[-1]["load"], 0.453125)
        self.assertEqual(shared[-2]["left"]["retained"], 10)
        self.assertEqual(shared[-2]["left"]["rejected_work"], 0)
        self.assertEqual(shared[-1]["left"]["retained"], 30)
        self.assertEqual(shared[-1]["left"]["resets"], 0)
        self.assertEqual(shared[-1]["left"]["total"], 34638)
        self.assertEqual(shared[-1]["left"]["rejected_work"], 18744)
        self.assertEqual(shared[-1]["right"]["total"], 42854)
        self.assertNotIn("retained", shared[-1]["right"])
        for path in data["paths"]:
            self.assertEqual(path["rows"][14]["tag"], "newton")
            self.assertEqual(path["rows"][15]["tag"], "ok")
        rows = data["paths"][0]["rows"]
        self.assertEqual(len(rows[14]["changes"]), 18)
        self.assertEqual(rows[-1]["tag"], "open")
        self.assertEqual(totals(rows, markers=True), totals(rows[:-1], markers=True))
        attempt = copy.deepcopy(rows[0])
        attempt["changes"] = [[1, "reset"]]
        self.assertEqual(totals([attempt], markers=True)[attempt["to"]]["resets"], 1)
        attempt["changes"][0][1] = "other"
        with self.assertRaisesRegex(ValueError, "unknown repartition"):
            totals([attempt], markers=True)

    def test_last_shared_load_of_retained_generation_18(self):
        root = EVIDENCE.with_name("retain-96875")
        page = (root / "index.html").read_bytes()
        data = json.loads(page.split(b'id="data">')[1].split(b"</script>")[0])
        self.assertEqual(data["schema"], "griffiths-retain-paths/1")
        self.verify_traces(root, page, data, RETAIN_LABELS)
        shared = shared_points(data["paths"], detail=True)
        self.assertEqual(data["shared"], shared)
        self.assertEqual(len(shared), 115)
        last = shared[-1]
        self.assertEqual(last["load"], 0.96875)
        for key, expected in (
            ("left", [144, 3, 388415, 42579, 430994]),
            ("right", [166, 5, 960354, 124178, 1084532]),
        ):
            self.assertEqual(
                [
                    last[key][k]
                    for k in (
                        "accepted",
                        "rejected",
                        "accepted_work",
                        "rejected_work",
                        "total",
                    )
                ],
                expected,
            )
        self.assertEqual((last["left"]["retained"], last["left"]["resets"]), (144, 0))
        trial = data["paths"][0]["rows"][146]
        self.assertEqual(
            (trial["tag"], trial["from"], trial["to"]), ("ok", 0.96484375, 0.96875)
        )
        self.assertEqual(len(trial["changes"]), 6)
        self.assertEqual(data["paths"][1]["state"], "failed")

    def test_retention_after_two_line_search_rejections(self):
        root = EVIDENCE.with_name("retain-70")
        page = (root / "index.html").read_bytes()
        data = json.loads(page.split(b'id="data">')[1].split(b"</script>")[0])
        self.assertEqual(data["schema"], "griffiths-retain-paths/1")
        self.verify_traces(root, page, data, RETAIN_LABELS)
        shared = shared_points(data["paths"], detail=True)
        self.assertEqual(shared, data["shared"])
        self.assertEqual(len(shared), 52)
        by_load = {entry["load"]: entry for entry in shared}
        self.assertNotIn(0.47265625, by_load)
        self.assertEqual(by_load[0.46875]["left"]["rejected"], 1)
        self.assertEqual(by_load[0.4765625]["left"]["rejected"], 3)
        rows = data["paths"][0]["rows"]
        self.assertEqual([r["tag"] for r in rows[17:19]], ["lineSearch"] * 2)
        for load, left, right in (
            (0.53125, 91181, 89799),
            (0.625, 131906, 186551),
            (0.703125, 161431, 321225),
            (0.71875, 166148, 325858),
        ):
            point = by_load[load]
            self.assertEqual(point["left"]["total"], left)
            self.assertEqual(point["right"]["total"], right)
            self.assertEqual(point["left"]["retained"], 46)
            self.assertEqual(point["left"]["resets"], 0)
        self.assertEqual(by_load[0.703125]["right"]["rejected_work"], 64469)
        self.assertEqual(by_load[0.703125]["left"]["rejected_work"], 42579)

    def test_output_and_mode_guards(self):
        with self.assertRaisesRegex(ValueError, "one comparison"):
            collect([], retain=True, secant=True)
        with tempfile.TemporaryDirectory() as tmp:
            folder = Path(tmp)
            with self.assertRaisesRegex(ValueError, "outside"):
                archive((folder, folder), folder / "new", retain=True)
            with self.assertRaisesRegex(ValueError, "new archive"):
                archive((), folder)

    def test_matched_load_and_failed_linear_work(self):
        fresh = compare(self.data["paths"], baseline())
        self.assertTrue(all(self.data[k] == v for k, v in fresh.items()))
        self.assertEqual(fresh["original_schedule_prefix"], 19)
        self.assertEqual(fresh["original_decision_prefix"], 19)
        last = fresh["shared"][-1]
        self.assertEqual(last["load"], 0.45703125)
        for p, side, total, discarded, failed, returns in zip(
            self.data["paths"],
            ("left", "right"),
            (92691, 71175),
            (45682, 23734),
            (38692, 16744),
            (8, 4),
            strict=True,
        ):
            self.assertEqual(last[side]["total"], total)
            self.assertEqual(last[side]["rejected_work"], discarded)
            row = p["rows"][14]
            self.assertEqual(row["tag"], "gmres")
            self.assertEqual(row["limit"], 3000)
            self.assertEqual(sum(row["linear"]) + row["limit"], failed)
            self.assertEqual(len(row["returns"]), returns)
            self.assertTrue(
                all(row["force"][j] == row["force"][0] for j in row["returns"])
            )

    def test_never_include_a_later_cutback_or_partial_attempt(self):
        rows = self.data["paths"][0]["rows"]
        self.assertEqual(totals(rows[:14]), totals(rows[:15]))
        self.assertEqual(totals(rows[:19]), totals(rows))
        with self.assertRaisesRegex(ValueError, "interrupted"):
            totals(rows + [rows[-1]])
        changed = copy.deepcopy(self.data["paths"])
        changed[0]["rows"][0]["force"][-1] *= 0.99
        self.assertEqual(compare(changed, baseline())["original_decision_prefix"], 0)

    def test_no_interval_interpolation(self):
        a = {"from": 0, "to": 0.25, "tag": "ok", "linear": [1]}
        b = a | {"to": 0.25000001}
        self.assertEqual(
            compare([{"rows": [a]}, {"rows": [b]}], baseline())["shared"], []
        )
        with self.assertRaisesRegex(ValueError, "parent"):
            totals([a, b])

    def test_guard_render_and_publication(self):
        hostile = copy.deepcopy(self.data)
        hostile["paths"][0]["rows"][0]["reason"] = "</script><script>unexpected()"
        content = html(hostile, 30)
        self.assertNotIn(b"</script><script>unexpected", content)
        self.assertIn(b'<meta http-equiv="refresh" content="30">', content)
        for p in hostile["paths"]:
            p["state"] = "failed"
        self.assertNotIn(b'<meta http-equiv="refresh"', html(hostile, 30))
        with tempfile.TemporaryDirectory() as directory:
            job = Path(directory)
            with self.assertRaisesRegex(ValueError, "outside"):
                monitor((job, job), job / "case.html")
