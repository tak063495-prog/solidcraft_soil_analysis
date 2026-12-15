import unittest

from face_view import OUT, PAGE, catalog, check, load, render


class FaceView(unittest.TestCase):
    def test_archive(self):
        data = catalog()
        self.assertEqual(render(data), PAGE.read_bytes())
        self.assertEqual(data["principal"], 733)
        self.assertEqual(len(data["rows"]), 72)
        self.assertEqual(len({tuple(r[:4]) for r in data["rows"]}), 72)
        self.assertEqual(sum(r[6] for r in data["rows"] if r[3] == "all"), 1874 * 8)
        self.assertEqual(
            sum(r[6] - r[7] for r in data["rows"] if r[3] == "all"), 821 + 820
        )

    def test_invalid_results(self):
        r = load(OUT)["cases"]["p8"]["plus"]["windows"]["stick"]
        for update in (
            {"below": 829},
            {"peak_ratio": 1e-12},
            {"peak_step": 0},
            {"enclosed": 830},
            {"first": 2},
        ):
            with self.assertRaises(ValueError):
                check({**r, **update})
