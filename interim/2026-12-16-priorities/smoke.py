"""Verify extraction, the offline viewer, and a fresh run through Run.cmd."""

import csv
import hashlib
import json
import subprocess
import sys
import tempfile
import zipfile
from pathlib import Path

from playwright.sync_api import sync_playwright


def digest(file):
    return hashlib.sha256(file.read_bytes()).hexdigest()


def page_check(folder, edge, shots, diagnosis):
    with sync_playwright() as engine:
        browser = engine.chromium.launch(executable_path=str(edge), headless=True)
        page = browser.new_context(offline=True).new_page()
        errors = []
        page.on("pageerror", lambda exc: errors.append(str(exc)))
        page.on(
            "request",
            lambda r: errors.append(r.url) if not r.url.startswith("file:") else None,
        )
        for width in (1280, 375):
            page.set_viewport_size({"width": width, "height": 1024})
            page.goto((folder / "index.html").resolve().as_uri())
            assert not errors, errors
            assert page.evaluate("document.documentElement.scrollWidth") <= width
            assert page.inner_text("#mean") == "0.815756 mm"
            assert page.inner_text("#reaction") == "110.000 kN"
            assert page.locator("#bounds .plotline").count() == 7
            assert page.locator("#rust tr").count() == 3
            assert page.locator("#layouts tr").count() == 6
            assert "0.036878" in page.inner_text("#gaps")
            assert "9.5300982e-11" in page.inner_text("#minus")
            page.screenshot(path=shots / f"precision-{width}.png")
            for mesh in ("96", "768", "2592"):
                page.select_option("#mesh", value=mesh)
                for i in range(4):
                    page.locator("#phases button").nth(i).click()
                    assert page.locator("#levels .selected").count() == 1
                    assert "NaN" not in page.inner_text("body")
            page.select_option("#mode", index=1)
            assert "0.000000 mm" in page.inner_text("#probe")
            page.locator("#map").press("ArrowLeft")
            assert "0.490" in page.inner_text("#probe")
            page.set_input_files("#open", str(folder / "nc-results.json"))
            page.wait_for_function(
                "document.querySelector('#diagnosis').textContent.includes('選択')"
            )
            page.set_input_files("#open", str(diagnosis))
            page.wait_for_function(
                "document.querySelector('#diagnosis').textContent.includes('96要素の全工程の診断値と一致')"
            )
            assert not errors, errors
        browser.close()


def check(archive, edge, shots):
    if not __debug__:
        raise RuntimeError("enable assertions")
    shots.mkdir(parents=True, exist_ok=True)
    assert digest(archive) == archive.with_suffix(".zip.sha256").read_text().split()[0]
    with tempfile.TemporaryDirectory(prefix="SC precision ") as root:
        with zipfile.ZipFile(archive) as z:
            assert z.testzip() is None
            z.extractall(root)
        folder = Path(root) / archive.stem
        for row in (folder / "SHA256SUMS.txt").read_text().splitlines():
            h, name = row.split("  ", 1)
            assert digest(folder / name) == h
        with (folder / "results.csv").open(encoding="utf-8-sig", newline="") as f:
            assert len(list(csv.DictReader(f))) == 12
        for n in ("96", "768", "2592"):
            src = folder / "examples" / n
            subprocess.run(
                [
                    folder / "soil-fem-3d.exe",
                    "prepare-durable-stages-job",
                    src / "mesh.json",
                    src / "ground.json",
                    src / "case.json",
                    "12",
                    folder / ("test" + n),
                ],
                check=True,
            )
        subprocess.run(
            ["cmd.exe", "/d", "/c", "Run.cmd"],
            input=b"1\r\n",
            cwd=folder,
            timeout=240,
            check=True,
        )
        (path,) = (folder / "jobs").glob("96-*/diagnosis.json")
        data = json.loads(path.read_bytes())
        ref = json.loads((folder / "nc-results.json").read_bytes())["layouts"][
            "inward-2"
        ]["runs"][0]
        assert data["state"] == "succeeded" and data["stages"] == ref["stages"]
        page_check(folder, edge, shots, path)
        print("Checksums, all three inputs, Run.cmd and both viewport widths passed.")


if __name__ == "__main__":
    check(*map(Path, sys.argv[1:]))
