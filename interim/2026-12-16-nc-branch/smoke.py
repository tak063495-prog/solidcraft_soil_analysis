"""Check the unpacked diagnostic kit in a separate folder, offline."""

import hashlib
import json
import subprocess
import sys
import tempfile
import zipfile
from pathlib import Path

from playwright.sync_api import sync_playwright


def check_browser(folder, edge, shots):
    with sync_playwright() as engine:
        browser = engine.chromium.launch(executable_path=str(edge), headless=True)
        context = browser.new_context(offline=True)
        page = context.new_page()
        failures = []
        page.on("pageerror", lambda e: failures.append(str(e)))
        page.on(
            "request",
            lambda req: (
                failures.append(req.url) if not req.url.startswith("file:") else None
            ),
        )
        for w in (1280, 375):
            page.set_viewport_size({"width": w, "height": 850})
            page.goto((folder / "index.html").resolve().as_uri())
            assert not failures, failures
            assert page.evaluate("document.documentElement.scrollWidth") <= w
            assert page.locator("#cases button").count() == len(
                list((folder / "examples").iterdir())
            )
            assert "16 点" in page.inner_text("#info")
            assert "未完了" in page.inner_text("#state")
            assert page.locator("#steps tr").count() == 4
            assert page.locator("#limits tr").count() == 3
            assert "56.484452" in page.inner_text("#limits")
            assert "平衡点あり" in page.inner_text("#limits")
            assert page.locator(".scroll").evaluate_all(
                "xs => xs.every(x => x.scrollWidth <= x.clientWidth+1)"
            )
            assert "56.484436989%" in page.inner_text("#steps")
            assert "56.484460831%" in page.inner_text("#steps")
            page.screenshot(path=str(shots / f"kit-{w}.png"), full_page=True)
            page.locator("#cases button").last.click()
            assert page.inner_text("#state") == "完了" and "0 kN" in page.inner_text(
                "#hold"
            )
            assert "不要" in page.inner_text("#info")
            for mode in ("fine", "base", "forward"):
                page.select_option("#path", mode)
                assert "反転" in page.inner_text("#sign")
                page.locator("#cursor").fill("0")
                assert page.inner_text("#sign") == "正"
                assert page.locator("svg polyline").count() == 1
            report = json.loads((folder / "diagnoses/original.json").read_bytes())
            report["stages"][0]["name"] = "<img src=x onerror=alert(1)>"
            for codec in ("utf-8", "utf-16"):
                blob = json.dumps(report).encode(codec)
                page.set_input_files(
                    "#file",
                    {
                        "name": "診断.json",
                        "mimeType": "application/json",
                        "buffer": blob,
                    },
                )
                page.wait_for_function(
                    "document.querySelector('#title').textContent.includes('診断.json')"
                )
                assert (
                    "<img" in page.inner_text("#steps")
                    and not page.locator("img").count()
                )
            report["stages"][-1]["accepted_progress"] = 2
            page.set_input_files(
                "#file",
                {
                    "name": "bad.json",
                    "mimeType": "application/json",
                    "buffer": json.dumps(report).encode(),
                },
            )
            page.wait_for_function(
                "document.querySelector('#error').textContent.length>0"
            )
            assert "診断.json" in page.inner_text("#title")
            assert not failures, failures
        browser.close()


def smoke(archive, edge, shots):
    if not __debug__:
        raise RuntimeError("checks require assertions")
    assert (
        hashlib.sha256(archive.read_bytes()).hexdigest()
        == archive.with_suffix(".zip.sha256").read_text().split()[0]
    )
    with tempfile.TemporaryDirectory() as work:
        with zipfile.ZipFile(archive) as z:
            assert z.testzip() is None
            z.extractall(work)
        folder = Path(work) / archive.stem
        for entry in (folder / "SHA256SUMS.txt").read_text().splitlines():
            expected, name = entry.split("  ")
            assert hashlib.sha256((folder / name).read_bytes()).hexdigest() == expected
        check_browser(folder, edge, shots)
        exe = folder / "soil-fem-3d.exe"
        for src in (folder / "examples").iterdir():
            job = Path(work) / src.name
            subprocess.check_call(
                [
                    exe,
                    "prepare-durable-stages-job",
                    src / "mesh.json",
                    src / "ground.json",
                    src / "case.json",
                    "10",
                    job,
                ],
                stdout=subprocess.DEVNULL,
            )
            report = json.loads(
                subprocess.check_output([exe, "diagnose-stages-job", job])
            )
            saved = json.loads(
                (folder / "diagnoses" / (src.name + ".json")).read_bytes()
            )
            assert report["state"] == "prepared" and report["stages"] == []
            assert report["constraint_set_gaps"] == saved["constraint_set_gaps"]
        print("Offline viewer, checksums and all sample inputs passed.", flush=True)
        for runner, case, args in [
            ("pwsh", "original", ["-PrepareOnly"]),
            ("cmd", "coarse3", []),
        ]:
            if runner == "cmd":
                subprocess.run(
                    ["cmd.exe", "/d", "/c", "Run.cmd"],
                    cwd=folder,
                    input=b"1\r\n",
                    check=True,
                    timeout=180,
                )
            else:
                subprocess.check_call(
                    [
                        "pwsh.exe",
                        "-NoProfile",
                        "-File",
                        folder / "Run.ps1",
                        "-CaseName",
                        case,
                        *args,
                    ]
                )
            (report,) = list((folder / "jobs").glob(case + "-*/diagnosis.json"))
            data = json.loads(report.read_bytes())
            if args:
                assert (
                    data["state"] == "prepared"
                    and data["constraint_set_gaps"][0]["node_set"] == "bottom"
                )
            else:
                saved = json.loads((folder / "diagnoses/coarse3.json").read_bytes())
                assert (
                    data["state"] == "succeeded"
                    and data["excavation_release_norm_kn"] == 0
                )
                assert data["stages"] == saved["stages"]
        print("Both Windows runner checks passed.")


if __name__ == "__main__":
    smoke(*map(Path, sys.argv[1:]))
