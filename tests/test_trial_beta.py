"""The offline result reader must map a digest to a unique sample and load."""

import json
import unittest

from scripts import check_trial_beta
from scripts import trial_pack as pack


class BetaReader(unittest.TestCase):
    def setUp(self):
        self.samples = [
            {"id": key, "fingerprint": pack.sha(key.encode())} for key in pack.SAMPLES
        ]
        self.catalog = {
            key: [
                {"fingerprint": pack.sha((key if i == 4 else key + str(i)).encode())}
                for i in range(1, 21)
            ]
            for key in pack.trial_pressure.COLUMNS
        }

    def home(self):
        template = (pack.HERE / "trial_home.html").read_text(encoding="utf8")
        script = (pack.HERE / "trial_result.js").read_text(encoding="utf8")
        rows = [[r["fingerprint"] for r in rows] for rows in self.catalog.values()]
        return (
            template.replace("__RESULT_VIEW__", script)
            .replace("__SAMPLES__", json.dumps(self.samples))
            .replace("__PRESSURE_DIGESTS__", json.dumps(rows))
        )

    def test_standard_overlap(self):
        check_trial_beta.validate_reader(self.home(), self.catalog)

    def test_wrong_one_kpa(self):
        self.catalog["Column"][3]["fingerprint"] = "f" * 64
        with self.assertRaises(AssertionError):
            check_trial_beta.validate_reader(self.home(), self.catalog)

    def test_unrelated_example_collision(self):
        self.catalog["MccColumn"][19]["fingerprint"] = self.samples[3]["fingerprint"]
        with self.assertRaises(AssertionError):
            check_trial_beta.validate_reader(self.home(), self.catalog)

    def test_wrong_load_index(self):
        home = self.home()
        self.catalog["Column"][:2] = reversed(self.catalog["Column"][:2])
        with self.assertRaises(AssertionError):
            check_trial_beta.validate_reader(home, self.catalog)

    def test_swapped_columns(self):
        self.samples[:2] = reversed(self.samples[:2])
        with self.assertRaises(AssertionError):
            check_trial_beta.validate_reader(self.home(), self.catalog)
