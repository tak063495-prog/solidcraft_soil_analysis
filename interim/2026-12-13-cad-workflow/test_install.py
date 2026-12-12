"""Installation must work in a checkout containing just the tracked README."""

import hashlib
import sys
import tempfile
import unittest
from pathlib import Path
from zipfile import ZipFile

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "scripts"))
from install_solidcraft import CLI, install


class Portable(unittest.TestCase):
    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        root = Path(tmp.name)
        self.tools = root / "tools"
        self.archive = root / "portable.zip"
        self.folder = (
            self.tools / "solidcraft-1.0" / "solidcraft-1.0-windows-x64-portable"
        )
        self.readme = self.folder / "README.md"
        self.make(["README.md", "LICENSE", CLI])

    def make(self, names):
        with ZipFile(self.archive, "w") as z:
            for name in names:
                z.writestr(self.folder.name + "/" + name, name + "\r\n")
        self.lock = {
            "version": "1.0",
            "sha256": hashlib.sha256(self.archive.read_bytes()).hexdigest(),
        }

    def run_install(self):
        return install(self.archive, self.tools, self.lock)

    def test_clean_then_repeat(self):
        exe = self.run_install()
        self.assertEqual(exe.read_bytes(), (CLI + "\r\n").encode())
        self.assertEqual(exe, self.run_install())

    def test_tracked_readme(self):
        self.folder.mkdir(parents=True)
        self.readme.write_bytes(b"README.md\n")
        self.run_install()
        self.assertEqual(self.readme.read_bytes(), b"README.md\n")
        self.assertEqual(len(list(self.folder.iterdir())), 3)

    def test_foreign_readme(self):
        self.folder.mkdir(parents=True)
        self.readme.write_bytes(b"edited")
        with self.assertRaisesRegex(ValueError, "differs"):
            self.run_install()
        self.assertEqual(list(self.folder.iterdir()), [self.readme])

    def test_altered_executable(self):
        exe = self.run_install()
        exe.write_bytes(b"updated")
        with self.assertRaisesRegex(ValueError, "differs"):
            self.run_install()
        self.assertEqual(exe.read_bytes(), b"updated")

    def test_incomplete_input(self):
        self.make(["README.md"])
        with self.assertRaisesRegex(ValueError, "Incomplete"):
            self.run_install()
        self.assertFalse(self.tools.exists())

    def test_changed_zip(self):
        self.archive.write_bytes(b"other")
        with self.assertRaisesRegex(ValueError, "SHA256"):
            self.run_install()
        self.assertFalse(self.tools.exists())

    def test_unknown_content(self):
        self.folder.mkdir(parents=True)
        (self.folder / "personal.txt").write_bytes(b"keep")
        with self.assertRaisesRegex(ValueError, "Unexpected file"):
            self.run_install()
        self.assertFalse(self.readme.exists())

    def test_paths(self):
        for name in ("../extra", r"..\sub", "abc:stream", "outer/item", "..", ""):
            with self.subTest(name=name):
                self.make(["README.md", CLI, name])
                with self.assertRaisesRegex(ValueError, "Unexpected portable"):
                    self.run_install()
                self.assertFalse(self.tools.exists())


if __name__ == "__main__":
    unittest.main()
