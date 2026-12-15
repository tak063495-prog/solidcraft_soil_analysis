import csv
import json
import unittest
from pathlib import Path
from tempfile import TemporaryDirectory

from terminal_view import PAGE, TEMPLATE, render, validated
from verify_terminal_view import COLS, check_export


class TerminalView(unittest.TestCase):
    def test_matches_saved_material_data(self):
        data = validated()
        raw = PAGE.read_bytes()
        self.assertEqual(raw, render(data))
        prefix, suffix = TEMPLATE.read_text(encoding="utf8").split("@@DATA@@")
        self.assertEqual(
            json.loads(raw.decode().removeprefix(prefix).removesuffix(suffix)), data
        )
        with self.assertRaises(ValueError):
            render(["</script>"])

    def test_no_zero_for_missing_response(self):
        data = [
            {
                "trial": 1997,
                "series": "test",
                "width": 0.01,
                "points": [[1, 32, None, [0.01, 0.02, 0.03]]],
            }
        ]
        row = [1997, "test", 0.01, 0, 0, 0, 1, 32, "true", "", "", "", 1, 2, 3, 1, 2, 3]
        with TemporaryDirectory() as folder:
            path = Path(folder) / "test.csv"
            for value in ("", 0):
                row[9] = value
                with path.open("w", encoding="utf8", newline="") as stream:
                    csv.writer(stream).writerows([COLS, row])
                if value == "":
                    self.assertEqual(check_export(path, data), 1)
                else:
                    with self.assertRaises(ValueError):
                        check_export(path, data)
