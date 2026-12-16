"""Verify extraction, the offline viewer, and a fresh run through Run.cmd."""

import csv
import hashlib
import json
import subprocess
import tempfile
import zipfile
from pathlib import Path

from playwright.sync_api import sync_playwright


def digest(file):
    return hashlib.sha256(file.read_bytes()).hexdigest()


def page_check(folder, edge, shots, diagnosis, selected):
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
            page.set_viewport_size({"width": width, "height": 1000})
            page.goto((folder / "index.html").resolve().as_uri())
            assert not errors, errors

            def capture(name, width=width):
                assert page.evaluate("document.documentElement.scrollWidth") <= width
                assert not errors, errors
                page.screenshot(path=shots / f"{name}-{width}.png", full_page=True)

            assert page.inner_text("#mean") == "0.815574 mm"
            assert page.inner_text("#reaction") == "110.000 kN"
            capture("cell")
            page.uncheck("#mesh")
            for key in (
                "mild",
                "old",
                "2592",
                "192",
                "reference",
                "tight",
                "edge",
                "base",
                "corner",
                "align",
                "balanced",
            ):
                page.select_option("#model", key)
                for stage in range(4):
                    page.select_option("#stage", index=stage)
            page.select_option("#view", index=1)
            page.focus("#map")
            page.keyboard.press("ArrowUp")
            assert "0.510" in page.inner_text("#readout")
            page.set_input_files("#file", str(folder / "slope.json"))
            page.wait_for_function(
                "document.querySelector('#diagnosis').textContent.includes('一致しません')"
            )
            page.set_input_files("#file", str(diagnosis))
            page.wait_for_function(
                "document.querySelector('#diagnosis').textContent.includes('一致しました')"
            )
            assert page.input_value("#model") == selected
            compared = diagnosis.with_name("comparison.json")
            broken = diagnosis.with_name("broken.json")
            values = json.loads(compared.read_bytes())
            values["numerical_sha256"] = "0" * 64
            broken.write_text(json.dumps(values))
            page.set_input_files("#file", str(broken))
            page.wait_for_function(
                "document.querySelector('#diagnosis').textContent.includes('照合に失敗')"
            )
            page.set_input_files("#file", str(compared))
            page.wait_for_function(
                "document.querySelector('#diagnosis').textContent.includes('結果全体が一致') || document.querySelector('#diagnosis').textContent.includes('元の結果ファイルも一致')"
            )
            tabs = page.locator("nav button")
            tabs.nth(1).click()
            assert page.input_value("#cursor") == "3485"
            page.focus("#cursor")
            page.keyboard.press("Home")
            assert page.input_value("#cursor") == "1"
            page.click("#jump")
            assert page.input_value("#cursor") == "3485"
            for side in ("minus", "plus"):
                page.select_option("#side", side)
                for j in range(3):
                    page.select_option("#pair", index=j)
            capture("contact")
            tabs.nth(2).click()
            n = page.locator("#paths tr").count()
            assert n == 12
            for j in range(n):
                page.select_option("#run", index=j)
            capture("slope")
            tabs.first.click()
            assert not errors, errors
        browser.close()


def check(archive, edge, shots, *, balanced=False):
    selected = "balanced" if balanced else "192"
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
            assert len(list(csv.DictReader(f))) == 44
        for n in (
            "192",
            "old",
            "edge",
            "mild",
            "2592",
            "reference",
            "tight",
            "base",
            "corner",
            "align",
            "balanced",
        ):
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
            input=b"B\r\n" if balanced else b"1\r\n",
            cwd=folder,
            timeout=1200 if balanced else 240,
            check=True,
        )
        (path,) = (folder / "jobs").glob(f"{selected}-*/diagnosis.json")
        data = json.loads(path.read_bytes())
        ref = json.loads((folder / "cells.json").read_bytes())["results"][selected]
        assert data["state"] == "succeeded" and data["stages"] == ref["stages"]
        compare = json.loads(path.with_name("comparison.json").read_bytes())
        assert compare["diagnosis"] == data
        baseline = json.loads((folder / "numerical.json").read_bytes())[selected]
        assert baseline["artifact_sha256"] == ref["artifact"]
        from fingerprint import fingerprint

        actual = fingerprint(path.parent / "result.json")
        assert all(compare[k] == value for k, value in actual.items())
        assert actual["artifact_sha256"] == data["artifact_sha256"]
        for k in ("numerical_sha256", "timings"):
            assert actual[k] == baseline[k]
        page_check(folder, edge, shots, path, selected)
        print("Checksums, all eleven inputs, Run.cmd and both viewport widths passed.")


if __name__ == "__main__":
    import argparse

    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("archive", type=Path)
    parser.add_argument("edge", type=Path)
    parser.add_argument("shots", type=Path)
    parser.add_argument(
        "--balanced",
        action="store_true",
        help="Run the 2,592-element example instead of the quick test.",
    )
    check(**vars(parser.parse_args()))
