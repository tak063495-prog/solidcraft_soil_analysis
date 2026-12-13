import copy
import json
import tempfile
import unittest
from pathlib import Path

import numpy as np
from closed_audit import GRID, check_proposals, check_widths, proposal
from closed_step import (
    ACCEPTED,
    EXTRA,
    HERE,
    LEVELS,
    NEEDLE,
    PATHS,
    REPLACE,
    bundle,
    change,
    read,
    source,
    study_files,
)


def trial(start, end, a, b, accepted=True):
    return {
        "from": start,
        "to": end,
        "accepted": accepted,
        "path": {"masks": [a, b, b]},
    }


class ClosedStep(unittest.TestCase):
    def test_only_weighted_build_may_extend_the_study(self):
        for n, route, weighted in [
            (256, "opening-80", False),
            (512, "unlisted", True),
            (1, "original", True),
        ]:
            with self.assertRaisesRegex(ValueError, "unsupported"):
                study_files(None, None, n, route, weighted=weighted)

    def test_pinned_inputs_and_distinct_outputs(self):
        inputs = bundle()
        driver = read(HERE / PATHS["original"][0])["driver_sha256"]
        with tempfile.TemporaryDirectory() as tmp:
            base = Path(tmp)
            (base / "build.json").write_text(
                json.dumps({"driver_sha256": driver}), encoding="utf8"
            )
            results = set()
            for route in PATHS:
                for n in LEVELS:
                    raw = inputs[f"{route}-n{n}.json"]
                    path = source(base, route, n)
                    path.mkdir(parents=True)
                    file = path / "input.json"
                    file.write_bytes(raw)
                    ref, target, config, _, _ = study_files(
                        base, base, n, route, weighted=True
                    )
                    self.assertEqual(path, ref)
                    self.assertEqual(json.loads(raw), config)
                    self.assertNotIn(target, results)
                    self.assertFalse(target.exists())
                    results.add(target)
                    file.write_bytes(raw + b" ")
                    with self.assertRaisesRegex(ValueError, "reference inputs"):
                        study_files(base, base, n, route, weighted=True)

    def setUp(self):
        opened = (1 << 32) - 1
        t = (GRID - 1) / GRID
        self.before = [
            trial(i / GRID, (i + 1) / GRID, opened, opened) for i in range(GRID - 2)
        ]
        self.before += [
            trial(t - 1 / GRID, t, opened, 0, False),
            trial(t - 1 / GRID, t, opened, 0),
            trial(t, 1.0, 0, 0),
        ]
        self.after = copy.deepcopy(self.before[:-1])
        self.after.extend(
            trial(t + i / (4 * GRID), t + (i + 1) / (4 * GRID), 0, 0) for i in range(4)
        )
        self.counts = np.zeros(GRID, dtype=int)
        self.counts[-2:] = 32

    def test_exact_patch_scope(self):
        data = ("lead" + NEEDLE + "tail").encode()
        self.assertEqual(change(data), ("lead" + REPLACE + "tail").encode())
        for bad in (data + data, b"other"):
            with self.assertRaises(ValueError):
                change(bad)

    def test_weighted_patch_only_after_acceptance(self):
        raw = (NEEDLE + "middle" + ACCEPTED).encode()
        output = change(raw, weighted=True).decode()
        self.assertIn(NEEDLE, output)
        self.assertIn(EXTRA, output)
        self.assertIn("SCSA_C01_CLOSED_STOP", output)
        self.assertNotIn("step * 0.25", output)
        with self.assertRaisesRegex(ValueError, "accepted"):
            change(NEEDLE.encode(), weighted=True)

    def test_proposal_rounds_halves_up_and_only_in_full_contact(self):
        r = trial(0.0, 1 / GRID, 0, 0)
        r["path"].update(
            rejected=False,
            slip=0.455625,
            work=0.0,
            slip_budget=1.0,
            work_budget=1.0,
            next=1 / GRID,
        )
        # 4 S = 1.8225. The proposed count rounds from 1.5 to 2.
        self.assertEqual(proposal(r, GRID, 1e-12), (2 / GRID, 1.5 / GRID))
        r["path"]["work"] = 2.0
        self.assertEqual(proposal(r, GRID, 1e-12), (2 / GRID, 2 / GRID))
        r["path"].update(work=0.0, masks=[0, 1, 0])
        self.assertEqual(proposal(r, GRID, 1e-12), (2 / GRID, 2 / GRID))
        r["accepted"] = False
        with self.assertRaisesRegex(ValueError, "interior"):
            proposal(r, GRID, 1e-12)

    def test_replay_shortening_on_accepted_history(self):
        start = (GRID - 1) / GRID
        before = copy.deepcopy(self.before)
        before[-3]["path"]["masks"][2] = 0
        before[-4]["path"]["masks"][2] = 0
        before[-2]["path"]["masks"] = [0, 0, 0]
        before[-3]["path"]["masks"] = [0, 0, 0]
        for r in before:
            r["path"].update(
                rejected=not r["accepted"],
                slip=0.0,
                slip_budget=1.0,
                work=0.0,
                work_budget=1.0,
                next=1 / GRID,
            )
        before[-2]["path"]["slip"] = 0.81
        after = copy.deepcopy(before)
        after[-1]["to"] = start + 0.5 / GRID
        after.append(copy.deepcopy(before[-1]))
        after[-1]["from"] = start + 0.5 / GRID
        self.counts[-3] = 32
        checked = check_proposals(before, after, self.counts, GRID, 1e-12)
        self.assertEqual(checked["shorter_proposals"], 1)
        self.assertEqual(checked["first_changed_from"], start)
        with self.assertRaisesRegex(ValueError, "proposal"):
            check_proposals(before, before, self.counts, GRID, 1e-12)

    def test_acceptance_is_required_for_closure(self):
        metrics = check_widths(self.before, self.after, self.counts, GRID)
        self.assertEqual(metrics["all_capped_trials"], 4)
        self.assertEqual(metrics["first_changed_trial"], GRID + 1)
        self.assertEqual(metrics["first_changed_from"], (GRID - 1) / GRID)
        self.assertEqual(metrics["maximum_after_full"], 1 / (4 * GRID))
        self.after[-5]["path"]["masks"][0] = 0
        with self.assertRaisesRegex(ValueError, "committed"):
            check_widths(self.before, self.after, self.counts, GRID)

    def test_refuse_overlong_and_early_shortening(self):
        with self.assertRaisesRegex(ValueError, "exceeded"):
            check_widths(self.before, self.before, self.counts, GRID)
        self.after[0]["to"] /= 2
        with self.assertRaisesRegex(ValueError, "counts|closure"):
            check_widths(self.before, self.after, self.counts, GRID)


if __name__ == "__main__":
    unittest.main()
