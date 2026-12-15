"""Check extracted kit, checksum list, offline viewer and Windows runner."""

import csv
import hashlib
import json
import subprocess
import sys
import tempfile
import zipfile
from pathlib import Path

from playwright.sync_api import sync_playwright


def check_page(folder, browser, shots):
    with sync_playwright() as engine:
        app = engine.chromium.launch(executable_path=str(browser), headless=True)
        page = app.new_context(offline=True).new_page()
        errors = []
        page.on("pageerror", lambda exc: errors.append(str(exc)))
        page.on(
            "request",
            lambda r: errors.append(r.url) if not r.url.startswith("file:") else None,
        )
        for w in (1280, 375):
            page.set_viewport_size({"width": w, "height": 920})
            page.goto((folder / "index.html").resolve().as_uri())
            assert not errors, errors
            assert page.evaluate("document.documentElement.scrollWidth") <= w
            assert (
                page.locator("#pick option").count()
                == len(list((folder / "examples").iterdir())) - 2
            )
            assert page.locator("#rows tr").count() == 4
            assert page.locator("#open tr").count() == 2
            assert page.locator("#dif tr").count() == 4
            assert "96.11919%" in page.inner_text("#open")
            assert page.inner_text("#reaction") == "110.000 kN"
            assert "NaN" not in page.inner_text("#span")
            assert "全撤去" in page.inner_text("#phase")
            for name in json.loads((folder / "record.json").read_bytes())["cases"]:
                page.select_option("#pick", value=name)
                expected = page.evaluate(
                    """key=>{
                  const f=data.fields[key],i=f.xy.findIndex(([x,y])=>x===.5&&y===.5);
                  return f.settlement_mm[i][3].toFixed(5)
                }""",
                    name,
                )
                assert expected in page.inner_text("#probe")
            page.select_option("#pick", value="graded3")
            page.uncheck("#lines")
            page.check("#lines")
            assert not page.is_visible("#upper")
            page.locator("#rows button").nth(1).click()
            assert page.is_visible("#upper")
            assert page.inner_text("#reaction") == "125.000 kN"
            page.select_option("#pick", value="fine")
            assert page.inner_text("#sink") == "0.815791 mm"
            assert page.locator(".wrap").evaluate_all(
                "xs => xs.every(x => x.scrollWidth <= x.clientWidth+1)"
            ), page.locator(".wrap").evaluate_all(
                "xs=>xs.map(x=>[x.scrollWidth,x.clientWidth])"
            )
            page.screenshot(path=shots / f"cell-{w}.png", full_page=True)
            for f, expected in [
                ("diagnoses/air.json", "未完了"),
                ("diagnoses/t96.json", "全工程完了"),
                ("record.json", "確認してください"),
            ]:
                page.set_input_files("#file", folder / f)
                page.wait_for_function(
                    "s=>document.getElementById('status').textContent.includes(s)",
                    arg=expected,
                    timeout=3000,
                )
            assert not errors, errors
        app.close()


def smoke(archive, browser, shots):
    if not __debug__:
        raise RuntimeError("run without -O")
    shots.mkdir(parents=True, exist_ok=True)
    assert (
        hashlib.sha256(archive.read_bytes()).hexdigest()
        == archive.with_suffix(".zip.sha256").read_text().split()[0]
    )
    with tempfile.TemporaryDirectory(prefix="SC NC 01 ") as root:
        with zipfile.ZipFile(archive) as z:
            assert z.testzip() is None
            z.extractall(root)
        folder = Path(root) / archive.stem
        for entry in (folder / "SHA256SUMS.txt").read_text().splitlines():
            digest, name = entry.split("  ", 1)
            assert hashlib.sha256((folder / name).read_bytes()).hexdigest() == digest
        data = json.loads((folder / "record.json").read_bytes())
        with (folder / "results.csv").open(encoding="utf-8-sig", newline="") as f:
            assert len(list(csv.DictReader(f))) == 4 * len(data["cases"])
        (folder / "preflight").mkdir()
        for name in data["cases"] | data["open"]:
            src = folder / "examples" / name
            target = folder / "preflight" / name
            binary = folder / "soil-fem-3d.exe"
            subprocess.run(
                [
                    binary,
                    "prepare-durable-stages-job",
                    src / "mesh.json",
                    src / "ground.json",
                    src / "case.json",
                    "10",
                    target,
                ],
                check=True,
                stdout=subprocess.DEVNULL,
            )
            check = json.loads(
                subprocess.check_output([binary, "diagnose-stages-job", target])
            )
            assert check["state"] == "prepared" and not check["constraint_set_gaps"]
        check_page(folder, browser, shots)
        print("Offline browser and checksums passed.", flush=True)
        for num, name in [(1, "fast12"), (2, "dense8"), (7, "graded3")]:
            subprocess.run(
                ["cmd.exe", "/d", "/c", "Run.cmd"],
                input=f"{num}\r\n".encode(),
                cwd=folder,
                timeout=240,
                check=True,
            )
            (path,) = (folder / "jobs").glob(name + "-*/diagnosis.json")
            info = json.loads(path.read_bytes())
            assert (
                info["state"] == "succeeded"
                and info["stages"] == data["cases"][name]["stages"]
            )
            assert info["excavation_release_norm_kn"] == 0
            assert not info["constraint_set_gaps"]
        print("All three runner checks passed.")


if __name__ == "__main__":
    smoke(*map(Path, sys.argv[1:]))
