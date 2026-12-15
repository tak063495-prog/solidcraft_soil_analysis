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
    def test_legacy_reload_menus_keep_their_original_eleven_reports(self):
        saved = Path(__file__).parent / "fixtures/trial-contact-v1-8.html"
        template = saved.read_bytes().replace(b"\r\n", b"\n")
        current = trial_contact.contents()
        for version in ("1.7", "1.8"):
            with self.subTest(version=version):
                menu = template.replace(
                    "試用版 1.8".encode(), f"試用版 {version}".encode()
                )
                old = trial_contact.contents(legacy_menu=menu, version=version)
                self.assertEqual(list(old), ["index.html", *trial_contact.REPORTS_17])
                self.assertEqual(old.pop("index.html"), menu)
                for name, body in old.items():
                    self.assertEqual(current[name], body)
                with self.assertRaisesRegex(ValueError, version + " contact menu"):
                    trial_contact.contents(legacy_menu=menu + b" ", version=version)

    def test_material_page_is_pinned_and_separate_from_the_five_jobs(self):
        raw = trial_pack.material_page()
        self.assertIn("点 351".encode(), raw)
        home = (trial_pack.HERE / "trial_home.html").read_bytes()
        self.assertIn(b'href="material.html"', home)
        self.assertIn(b'href="contact/c01/shear-floor.html"', home)
        self.assertIn(b'href="contact/c02/face-balance.html"', home)
        self.assertIn(b'href="tangent.html"', home)
        tangent = trial_pack.tangent_page()
        self.assertIn("1,728 成分".encode(), tangent)
        with tempfile.TemporaryDirectory() as root:
            file = Path(root) / "material.html"
            file.write_bytes(raw + b" ")
            with self.assertRaisesRegex(ValueError, "NC-01"):
                trial_pack.material_page(file)
            file.write_bytes(tangent + b" ")
            with self.assertRaisesRegex(ValueError, "NC-01"):
                trial_pack.tangent_page(file)

    def test_navigation_is_local_and_separate_from_jobs(self):
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            top = root / "index.html"
            top.write_bytes((trial_pack.HERE / "trial_home.html").read_bytes())
            self.assertIn(b'href="contact/index.html"', top.read_bytes())
            dest = root / "contact"
            trial_contact.include(dest)
            files = trial_contact.contents()
            self.assertEqual(len(files), 19)
            self.assertEqual(
                tuple(
                    n.replace("chain-depth", "chain-view")
                    for n in trial_contact.REPORTS
                ),
                trial_contact.REPORTS_114,
            )
            self.assertEqual(
                tuple(
                    n.replace("chain-depth", "chain-range")
                    for n in trial_contact.REPORTS
                ),
                trial_contact.REPORTS_116,
            )
            self.assertEqual(
                tuple(
                    n.replace("chain-depth", "chain-resumed")
                    for n in trial_contact.REPORTS
                ),
                trial_contact.REPORTS_118,
            )
            self.assertEqual(
                tuple(
                    n.replace("chain-depth", "chain-detail")
                    for n in trial_contact.REPORTS
                ),
                trial_contact.REPORTS_121,
            )
            self.assertEqual(
                tuple(
                    n.replace("chain-depth", "chain-gram")
                    for n in trial_contact.REPORTS
                ),
                trial_contact.REPORTS_124,
            )
            self.assertEqual(trial_contact.REPORTS_126, tuple(trial_contact.REPORTS))
            with self.assertRaisesRegex(ValueError, "1.26 contact menu"):
                trial_contact.contents(legacy_menu=files["index.html"], version="1.26")
            with self.assertRaisesRegex(ValueError, "1.25 contact menu"):
                trial_contact.contents(legacy_menu=files["index.html"], version="1.25")
            with self.assertRaisesRegex(ValueError, "1.24 contact menu"):
                trial_contact.contents(legacy_menu=files["index.html"], version="1.24")
            with self.assertRaisesRegex(ValueError, "1.23 contact menu"):
                trial_contact.contents(legacy_menu=files["index.html"], version="1.23")
            with self.assertRaisesRegex(ValueError, "1.22 contact menu"):
                trial_contact.contents(legacy_menu=files["index.html"], version="1.22")
            with self.assertRaisesRegex(ValueError, "1.21 contact menu"):
                trial_contact.contents(legacy_menu=files["index.html"], version="1.21")
            with self.assertRaisesRegex(ValueError, "1.20 contact menu"):
                trial_contact.contents(legacy_menu=files["index.html"], version="1.20")
            with self.assertRaisesRegex(ValueError, "1.19 contact menu"):
                trial_contact.contents(legacy_menu=files["index.html"], version="1.19")
            with self.assertRaisesRegex(ValueError, "1.18 contact menu"):
                trial_contact.contents(legacy_menu=files["index.html"], version="1.18")
            with self.assertRaisesRegex(ValueError, "1.17 contact menu"):
                trial_contact.contents(legacy_menu=files["index.html"], version="1.17")
            with self.assertRaisesRegex(ValueError, "1.16 contact menu"):
                trial_contact.contents(legacy_menu=files["index.html"], version="1.16")
            with self.assertRaisesRegex(ValueError, "1.15 contact menu"):
                trial_contact.contents(legacy_menu=files["index.html"], version="1.15")
            with self.assertRaisesRegex(ValueError, "1.14 contact menu"):
                trial_contact.contents(legacy_menu=files["index.html"], version="1.14")
            self.assertEqual(
                tuple(n for n in trial_contact.REPORTS if n != "c02/chain-depth.html"),
                trial_contact.REPORTS_113,
            )
            self.assertIn("節点ごとの補正量".encode(), files["c02/chain-depth.html"])
            with self.assertRaisesRegex(ValueError, "1.13 contact menu"):
                trial_contact.contents(legacy_menu=files["index.html"], version="1.13")
            self.assertEqual(
                tuple(
                    n
                    for n in trial_contact.REPORTS
                    if n
                    not in (
                        "c01/shear-floor.html",
                        "c02/face-balance.html",
                        "c02/chain-depth.html",
                    )
                ),
                trial_contact.REPORTS_110,
            )
            self.assertIn("改善条件未達".encode(), files["c01/shear-floor.html"])
            for mode in (b'"bridge14"', b'"shear8"', b'"shear12"'):
                self.assertIn(mode, files["c01/shear-floor.html"])
            self.assertIn("2,282 増分".encode(), files["c02/face-balance.html"])
            self.assertEqual(
                set(trial_contact.REPORTS_112) - set(trial_contact.REPORTS_110),
                {"c01/recontact-bridge.html"},
            )
            with self.assertRaisesRegex(ValueError, "1.12 contact menu"):
                trial_contact.contents(legacy_menu=files["index.html"], version="1.12")
            self.assertEqual(
                set(trial_contact.REPORTS_111) - set(trial_contact.REPORTS_110),
                {"c01/closed-loading.html"},
            )
            with self.assertRaisesRegex(ValueError, "1.11 contact menu"):
                trial_contact.contents(legacy_menu=files["index.html"], version="1.11")
            with self.assertRaisesRegex(ValueError, "1.10 contact menu"):
                trial_contact.contents(legacy_menu=files["index.html"], version="1.10")
            self.assertEqual(
                set(trial_contact.REPORTS_110) - set(trial_contact.REPORTS_191),
                {"c02/history-rules.html"},
            )
            self.assertEqual(
                tuple(
                    n
                    for n in trial_contact.REPORTS_110
                    if n != "c02/history-rules.html"
                ),
                trial_contact.REPORTS_191,
            )
            self.assertEqual(
                set(trial_contact.REPORTS_191) - set(trial_contact.REPORTS_19),
                {"c02/onset.html"},
            )
            self.assertEqual(
                tuple(n for n in trial_contact.REPORTS_191 if n != "c02/onset.html"),
                trial_contact.REPORTS_19,
            )
            self.assertEqual(
                set(trial_contact.REPORTS_19) - set(trial_contact.REPORTS_17),
                {"c02/reload-local.html", "c02/reload-quarter.html"},
            )
            self.assertEqual(
                set(trial_contact.REPORTS_17) - set(trial_contact.REPORTS_16),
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
            with self.assertRaisesRegex(ValueError, "1.9 contact menu"):
                trial_contact.contents(legacy_menu=files["index.html"], version="1.9")
            self.assertIn("正側 7 件、負側 10 件".encode(), files["index.html"])
            self.assertIn("contact/c02/onset.html", top.read_text(encoding="utf8"))
            self.assertIn(
                "contact/c02/history-rules.html", top.read_text(encoding="utf8")
            )
            self.assertIn("3,327 件".encode(), files["c02/history-rules.html"])
            with self.assertRaisesRegex(ValueError, "1.9.1 contact menu"):
                trial_contact.contents(legacy_menu=files["index.html"], version="1.9.1")
            for version in ("1.7", "1.8"):
                self.assertEqual(
                    trial_contact.LEGACY[version][1], trial_contact.REPORTS_17
                )
                with self.assertRaisesRegex(ValueError, version + " contact menu"):
                    trial_contact.contents(
                        legacy_menu=files["index.html"], version=version
                    )
            self.assertNotEqual(trial_contact.MENU_17, trial_contact.MENU_18)
            self.assertIn("572 件".encode(), files["c02/reload-quarter.html"])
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

    def test_reload_links_new_findings_without_changing_saved_comparisons(self):
        name = "c02/reload-quarter.html"
        folder, _ = trial_contact.REPORTS[name]
        previous = (
            (trial_contact.INTERIM / folder / Path(name).name)
            .read_bytes()
            .replace(b"\r\n", b"\n")
        )
        updated = trial_contact.contents()[name]
        self.assertIn("負側 90 件が判定保留".encode(), previous)
        self.assertNotIn("負側 90 件が判定保留".encode(), updated)
        self.assertIn(b'href="onset.html"', updated)
        self.assertEqual(updated.split(b"<script>")[1], previous.split(b"<script>")[1])
        with self.assertRaisesRegex(ValueError, "unexpected reload note"):
            trial_contact.link_onset(updated)

    def test_windows_newlines_and_altered_data(self):
        with tempfile.TemporaryDirectory() as directory:
            source = Path(directory)
            files = trial_contact.contents()
            for name, (folder, _) in trial_contact.REPORTS.items():
                path = source / folder / Path(name).name
                path.parent.mkdir(exist_ok=True, parents=True)
                raw = (trial_contact.INTERIM / folder / path.name).read_bytes()
                path.write_bytes(raw.replace(b"\r\n", b"\n").replace(b"\n", b"\r\n"))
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
