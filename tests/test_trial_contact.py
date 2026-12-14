"""Portable tests of the offline comparison library in the Windows trial."""

import tempfile
import unittest
from html.parser import HTMLParser
from pathlib import Path

from scripts import trial_contact, trial_pack


class StaticLinks(HTMLParser):
    def __init__(self):
        super().__init__()
        self.targets = []

    def handle_starttag(self, tag, attrs):
        for key, value in attrs:
            if (
                key in ("href", "src")
                and value
                and not value.startswith(("#", "data:"))
            ):
                self.targets.append(value)


class ContactReports(unittest.TestCase):
    def test_navigation_is_local_and_separate_from_jobs(self):
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            top = root / "index.html"
            top.write_bytes((trial_pack.HERE / "trial_home.html").read_bytes())
            self.assertIn(b'href="contact/index.html"', top.read_bytes())
            dest = root / "contact"
            trial_contact.include(dest)
            files = trial_contact.contents()
            self.assertEqual(len(files), 12)
            self.assertEqual(
                set(trial_contact.REPORTS) - set(trial_contact.REPORTS_16),
                {"c02/reversal.html", "c02/reload.html"},
            )
            self.assertEqual(
                set(trial_contact.REPORTS_16) - set(trial_contact.REPORTS_15),
                {"c01/recontact-points.html", "c02/shear.html", "c02/reclosure.html"},
            )
            with self.assertRaisesRegex(ValueError, "1.5 contact menu"):
                trial_contact.contents(legacy_menu=files["index.html"])
            with self.assertRaisesRegex(ValueError, "1.6 contact menu"):
                trial_contact.contents(legacy_menu=files["index.html"], version="1.6")
            old_menu = files["index.html"].replace(
                "試用版 1.8".encode(), "試用版 1.7".encode()
            )
            old_files = trial_contact.contents(legacy_menu=old_menu, version="1.7")
            self.assertEqual(list(old_files), list(files))
            with self.assertRaisesRegex(ValueError, "1.7 contact menu"):
                trial_contact.contents(legacy_menu=files["index.html"], version="1.7")
            self.assertEqual(
                set(trial_pack.SAMPLES),
                {"Column", "MccColumn", "WetCycle", "WetRefined", "SeepageReset"},
            )
            for name, expected in files.items():
                file = dest / name
                self.assertEqual(file.read_bytes(), expected)
                links = StaticLinks()
                links.feed(file.read_text(encoding="utf8"))
                if name == "index.html":
                    self.assertEqual(
                        links.targets, ["../index.html", *trial_contact.REPORTS]
                    )
                for link in links.targets:
                    target = (file.parent / link).resolve()
                    self.assertTrue(
                        target.is_relative_to(root.resolve()) and target.is_file(),
                        (name, link),
                    )
            with self.assertRaises(FileExistsError):
                trial_contact.include(dest)

    def test_windows_newlines_and_altered_data(self):
        with tempfile.TemporaryDirectory() as directory:
            source = Path(directory)
            files = trial_contact.contents()
            for name, (folder, _) in trial_contact.REPORTS.items():
                path = source / folder / Path(name).name
                path.parent.mkdir(exist_ok=True, parents=True)
                path.write_bytes(files[name].replace(b"\n", b"\r\n"))
            self.assertEqual(trial_contact.contents(source), files)
            for name, (folder, _) in trial_contact.REPORTS.items():
                with self.subTest(report=name):
                    path = source / folder / Path(name).name
                    original = path.read_bytes()
                    path.write_bytes(original + b" ")
                    with self.assertRaisesRegex(
                        ValueError, "contact comparison changed"
                    ):
                        trial_contact.contents(source)
                    path.write_bytes(original)
