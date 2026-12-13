"""Check a trusted, locally built trial. Optionally exercise its solver or offline UI."""

import argparse
import base64
import csv
import io
import json
import math
import re
import subprocess
import tempfile
import zipfile
from pathlib import Path

if __package__:
    from . import trial_pack as pack
else:
    import trial_pack as pack


def check_files(folder):
    expected = {"index.html", "はじめに.txt", pack.LAUNCHER, "bin/" + pack.SOLVER}
    if (folder / "pressure.html").is_file():
        expected.add("pressure.html")
    for sample in pack.SAMPLES:
        expected.update(
            sample + "/" + file
            for file in (
                "report.html",
                "stage-summary.csv",
                "mesh.json",
                "ground.json",
                "stages.json",
            )
        )
    assert expected == {
        p.relative_to(folder).as_posix() for p in folder.rglob("*") if p.is_file()
    }
    with zipfile.ZipFile(folder.with_suffix(".zip")) as archive:
        assert len(archive.namelist()) == len(expected)
        for name in expected:
            assert (folder / name).read_bytes() == archive.read(
                folder.name + "/" + name
            )
    subprocess.run([folder / pack.LAUNCHER, "--check"], check=True)


def rerun(folder, output):
    for sample in pack.SAMPLES:
        dest = output / sample
        cmd = [folder / pack.LAUNCHER, "--verify", sample, dest]
        subprocess.run(cmd, check=True)
        result = (dest / "stage-results.json").read_bytes()
        log = (dest / "run.txt").read_text(encoding="utf-8-sig")
        assert f"{sample}  MATCH" in log
        assert log.count(pack.fingerprint(result)) == 2
        assert json.loads(result)["complete"] is True
        assert subprocess.run(cmd, check=False, capture_output=True).returncode != 0
        assert (dest / "stage-results.json").read_bytes() == result
        print(sample, "matched; existing output protected", flush=True)


def changed_inputs(folder):
    with tempfile.TemporaryDirectory() as directory:
        target = Path(directory) / "検査 用" / folder.name
        with zipfile.ZipFile(folder.with_suffix(".zip")) as archive:
            archive.extractall(target.parent)
        launcher = target / pack.LAUNCHER
        subprocess.run([launcher, "--check"], check=True)
        files = [
            "Column/mesh.json",
            "Column/ground.json",
            "Column/stages.json",
            "Column/report.html",
            "bin/" + pack.SOLVER,
        ]
        if (target / "pressure.html").is_file():
            files.append("pressure.html")
        for file in files:
            path = target / file
            original = path.read_bytes()
            path.write_bytes(original + b" ")
            assert (
                subprocess.run(
                    [launcher, "--check"], check=False, capture_output=True
                ).returncode
                != 0
            )
            dest = target.parent / "出力"
            assert (
                subprocess.run(
                    [launcher, "--verify-pressure", "Column", "2.5", dest]
                    if file == "pressure.html"
                    else [launcher, "--verify", "Column", dest],
                    check=False,
                    capture_output=True,
                ).returncode
                != 0
            )
            assert not dest.exists()
            path.write_bytes(original)
        subprocess.run([launcher, "--check"], check=True)
        print("Changed files rejected")


def contact_rows(folder):
    left, right = [], []
    for name, rows in (("WetCycle", left), ("WetRefined", right)):
        with (folder / name / "stage-summary.csv").open(
            encoding="utf8", newline=""
        ) as stream:
            rows.extend(csv.DictReader(stream))
    return list(zip(left, right, strict=True))


def inspect_pair(page, folder, sample, frames):
    panel = page.locator("#comparison")
    paired = sample in ("WetCycle", "WetRefined")
    if not paired:
        assert panel.is_hidden()
        return
    assert panel.is_visible()
    if panel.get_attribute("open") is None:
        panel.locator("summary").click()
    other = "WetCycle" if sample == "WetRefined" else "WetRefined"
    for i, (left, right) in enumerate(frames):
        page.locator("#graph button").nth(i).click()
        assert (
            page.locator("#pairStage").inner_text()
            == page.locator("#stage").inner_text()
        )
        assert page.evaluate("document.documentElement.scrollWidth <= innerWidth")
        rows = page.locator("#pairRows tr")
        assert rows.count() == len(pack.CONTACT_METRICS)
        values = rows.evaluate_all(
            "rows => rows.map(r=>Array.from(r.querySelectorAll('td'),c=>[c.title, c.innerText]))"
        )
        for (key, _, unit), row in zip(pack.CONTACT_METRICS, values, strict=True):
            x, y = float(left[key]), float(right[key])
            assert [float(title.split()[0]) for title, _ in row] == [x, y, y - x]
            diff = float(row[2][1].replace("−", "-"))
            assert abs(diff - (y - x)) <= abs(y - x) * 0.005
            assert row[2][0].endswith("ポイント" if unit == "%" else unit)
        for target in (other, sample):
            page.locator("#switchPair").click()
            assert (
                page.locator("#report").get_attribute("href")
                == f"{target}/report.html?step={i}"
            )
            assert (
                page.locator("#samples button[aria-pressed=true] strong").inner_text()
                == pack.SAMPLES[target][0]
            )
            assert (
                page.locator("#graph button").nth(i).get_attribute("aria-pressed")
                == "true"
            )
    if sample == "WetCycle":
        with page.expect_download() as download:
            page.locator("#pairCsv").click()
        with download.value.path().open(encoding="utf8", newline="") as stream:
            records = list(csv.DictReader(stream))
        assert len(records) == 7 * len(pack.CONTACT_METRICS)
        stages = (
            "initial_equilibrated",
            "shear",
            "open",
            "recontact",
            "reverse",
            "reload",
            "return",
        )
        for i, (left, right) in enumerate(frames):
            for j, (key, _, unit) in enumerate(pack.CONTACT_METRICS):
                entry = records[i * len(pack.CONTACT_METRICS) + j]
                assert entry["frame_index"] == str(i) and entry["stage"] == stages[i]
                assert entry["metric"] == key and entry["unit"] == unit
                assert entry["difference_unit"] == ("pp" if unit == "%" else unit)
                x, y = float(left[key]), float(right[key])
                assert float(entry["WetCycle"]) == x and float(entry["WetRefined"]) == y
                assert float(entry["refined_minus_cycle"]) == y - x


def inspect_home(context, folder, width):
    page = context.new_page()
    page.set_viewport_size({"width": width, "height": 880})
    page.goto((folder / "index.html").as_uri())
    assert page.locator("#samples button").count() == 5
    assert "29" in page.locator("#count").inner_text()
    page.locator("#how").click()
    assert page.locator("#rerun").get_attribute("open") is not None
    for i, sample in enumerate(pack.SAMPLES):
        page.locator("#samples button").nth(i).click()
        assert page.locator("#title").inner_text() == pack.SAMPLES[sample][0]
        if (folder / "pressure.html").exists():
            assert page.locator("#pressureLink").is_visible() == (i < 2)
            if i < 2:
                assert (
                    page.locator("#pressureLink").get_attribute("href")
                    == f"pressure.html#{sample}/4"
                )
        with (folder / sample / "stage-summary.csv").open(
            encoding="utf8", newline=""
        ) as stream:
            rows = list(csv.DictReader(stream))
        assert len(rows) == [3, 3, 7, 7, 9][i]
        assert page.locator("#graph button").count() == len(rows)
        for j, row in enumerate(rows):
            page.locator("#graph button").nth(j).click()
            current = float(page.locator("#values b").first.inner_text())
            assert abs(current - float(row["max_total_norm_mm"])) <= 0.0000051
            assert (
                page.locator("#report").get_attribute("href")
                == f"{sample}/report.html?step={j}"
            )
            assert page.evaluate("document.documentElement.scrollWidth <= innerWidth")
        inspect_pair(page, folder, sample, contact_rows(folder))
        if width > 800:
            for key in ("mesh", "ground", "stages", "csv"):
                name = "stage-summary.csv" if key == "csv" else key + ".json"
                with page.expect_download() as download:
                    page.locator("#" + key).click()
                assert (
                    download.value.path().read_bytes()
                    == (folder / sample / name).read_bytes()
                )
        with context.expect_page() as event:
            page.locator("#report").click()
        report = event.value
        report.set_viewport_size({"width": width, "height": 880})
        report.wait_for_selector("#step")
        assert int(report.locator("#step").input_value()) == len(rows) - 1
        assert report.locator("#stages tbody tr").count() == len(rows)
        buttons = report.locator("nav button")
        assert buttons.count() == (4 if i < 2 else 5)
        for tab in range(1, buttons.count()):
            buttons.nth(tab).click()
            report.wait_for_selector('iframe[data-ready="true"]:visible')
            child = report.frame_locator("iframe:visible")
            child.locator("body").wait_for()
            assert len(child.locator("body").inner_text()) > 10
        report.close()
        print(width, sample, "OK", flush=True)
    page.close()


def pressure_catalog(folder):
    html = (folder / "pressure.html").read_text(encoding="utf8")
    (data,) = re.findall(r"^const catalog=(.+);$", html, re.MULTILINE)
    catalog = json.loads(data)
    cases = catalog["cases"]
    assert tuple(cases) == pack.trial_pressure.COLUMNS
    table = base64.b64decode(catalog["csv"], validate=True)
    assert table == pack.trial_pressure.table(cases)
    assert len(list(csv.DictReader(io.StringIO(table.decode())))) == 40
    for key, rows in cases.items():
        template = (folder / key / "stages.json").read_bytes()
        assert len(rows) == 20
        for i, row in enumerate(rows, 1):
            assert row["pressure_kpa"] == i / 4
            assert base64.b64decode(
                row["deck"], validate=True
            ) == pack.trial_pressure.deck(template, i)
            assert 0 <= row["maximum_force_ratio"] <= 1e-8
            assert row["loaded_mm"] - row["remaining_mm"] == row["rebound_mm"]
    return cases


def rerun_pressure(folder, output):
    exe = folder / pack.LAUNCHER
    for tag, pressure in (
        ("Column", "1.001"),
        ("Column", "0"),
        ("Column", "-0.5"),
        ("MccColumn", "5.25"),
        ("MccColumn", "1.1"),
        ("WetCycle", "1"),
    ):
        dest = output / "invalid"
        failed = subprocess.run(
            [exe, "--verify-pressure", tag, pressure, dest],
            capture_output=True,
            check=False,
        )
        assert failed.returncode != 0 and not dest.exists()
    for key, rows in pressure_catalog(folder).items():
        for i, row in enumerate(rows, 1):
            dest = output / f"{key}-{i}"
            cmd = [exe, "--verify-pressure", key, str(i / 4), dest]
            subprocess.run(cmd, check=True)
            result = (dest / "stage-results.json").read_bytes()
            stage_input = (dest / "stages.json").read_bytes()
            assert stage_input == base64.b64decode(row["deck"])
            assert pack.fingerprint(result) == row["fingerprint"]
            data = json.loads(result)
            assert data["complete"] is True
            frames = data["frames"]
            assert [f["state"]["surface_pressure_kpa"] for f in frames] == [0, i / 4, 0]
            log = (dest / "run.txt").read_text(encoding="utf-8-sig")
            assert f"{key}  MATCH" in log and f"Pressure  {i / 4:.2f} kPa" in log
            for field, frame in zip(
                ("loaded_mm", "remaining_mm"), frames[1:], strict=True
            ):
                value = -1000 * frame["monitors"]["surface"]["mean_displacement_z_m"]
                assert math.isclose(row[field], value, rel_tol=1e-12)
                assert f"{row[field]:.5f} mm" in log
            if i == 4:
                assert (
                    pack.fingerprint((output / key / "stage-results.json").read_bytes())
                    == row["fingerprint"]
                )
                assert (
                    subprocess.run(cmd, check=False, capture_output=True).returncode
                    != 0
                )
                assert (dest / "stage-results.json").read_bytes() == result
                assert (dest / "stages.json").read_bytes() == stage_input
        print(key, "matched all 20 pressures", flush=True)


def inspect_pressure(context, folder, width, output):
    page = context.new_page()
    page.set_viewport_size({"width": width, "height": 900})
    catalog = pressure_catalog(folder)
    page.goto((folder / "pressure.html").as_uri() + "#MccColumn/9")
    assert page.locator("#pressure").input_value() == "9"
    assert "MccColumn" in page.locator("#caseId").inner_text()
    for key, rows in catalog.items():
        page.locator("#" + key).click()
        for i, row in enumerate(rows, 1):
            page.locator("#pressure").fill(str(i))
            assert page.locator("#pressureText").inner_text() == f"{i / 4:.2f}"
            for field in ("loaded", "remaining", "rebound"):
                actual = float(page.locator("#" + field).inner_text())
                assert abs(actual - row[field + "_mm"]) <= 0.0000051
            assert (
                page.locator("#standard").get_attribute("href")
                == key + "/report.html?step=1"
            )
            assert (
                page.locator("#deck").get_attribute("href").split(",")[1] == row["deck"]
            )
            assert page.evaluate("document.documentElement.scrollWidth<=innerWidth")
        assert page.locator("#more").is_disabled()
        page.locator("#less").click()
        assert page.locator("#pressure").input_value() == "19"
        page.locator("#reset").click()
        assert page.locator("#pressure").input_value() == "4"
        box = page.locator("#plot").bounding_box()
        page.locator("#plot").click(
            position={"x": 36 + (box["width"] - 52) / 2, "y": 80}
        )
        assert page.locator("#pressure").input_value() == "10"
        with page.expect_download() as deck:
            page.locator("#deck").click()
        assert deck.value.path().read_bytes() == base64.b64decode(rows[9]["deck"])
    with page.expect_download() as table:
        page.locator("#csv").click()
    assert table.value.path().read_bytes() == pack.trial_pressure.table(catalog)

    def submit(raw, state):
        page.locator("#file").set_input_files(
            {
                "name": "stage-results.json",
                "mimeType": "application/json",
                "buffer": raw,
            }
        )
        page.wait_for_selector(f'#match[data-state="{state}"]')

    if output:
        for key, i in (("Column", 1), ("MccColumn", 20)):
            raw = (output / f"{key}-{i}" / "stage-results.json").read_bytes()
            submit(raw, "match")
            assert key in page.locator("#match").inner_text()
            assert int(page.locator("#pressure").input_value()) == i
            altered = raw.replace(
                b'"relative_force_residual": ',
                b'"relative_force_residual": 0.0,"changed": ',
                1,
            )
            submit(altered, "error")
            assert int(page.locator("#pressure").input_value()) == i
            timed = re.sub(rb'("elapsed_seconds": )[0-9.e+\-]+', rb"\g<1>2.25", raw)
            assert timed != raw
            submit(timed, "match")
            page.locator("#reset").click()
            assert page.locator("#match").get_attribute("data-state") == "idle"
    submit(b"{", "error")
    submit(b" " * 2097153, "error")
    assert "大きすぎ" in page.locator("#match").inner_text()
    page.close()
    print(width, "40 pressures, downloads and local file checks OK", flush=True)


def offline(folder, edge, output=None):
    from playwright.sync_api import sync_playwright

    problems = []
    with sync_playwright() as driver:
        browser = driver.chromium.launch(executable_path=edge, headless=True)
        context = browser.new_context(offline=True)
        context.set_default_timeout(10000)
        context.on(
            "page", lambda page: page.on("pageerror", lambda e: problems.append(str(e)))
        )
        context.on(
            "request",
            lambda req: (
                problems.append(req.url)
                if req.url.startswith(("http:", "https:"))
                else None
            ),
        )
        for width in (1280, 375):
            inspect_home(context, folder, width)
            if (folder / "pressure.html").is_file():
                inspect_pressure(context, folder, width, output)
        browser.close()
    assert not problems, problems


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("folder", type=Path)
    cli.add_argument("--rerun", type=Path, metavar="NEW_FOLDER")
    cli.add_argument("--edge", type=Path, metavar="MSEDGE_EXE")
    args = cli.parse_args()
    if not __debug__:
        cli.error("enable assertions")
    folder = args.folder.resolve()
    check_files(folder)
    changed_inputs(folder)
    if args.rerun:
        args.rerun.mkdir()
        rerun(folder, args.rerun.resolve())
        if (folder / "pressure.html").is_file():
            rerun_pressure(folder, args.rerun.resolve())
    if args.edge:
        offline(folder, args.edge.resolve(), args.rerun)
