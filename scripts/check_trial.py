"""Check a trusted, locally built trial. Optionally exercise its solver or offline UI."""

import argparse
import csv
import json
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
        for file in (
            "Column/mesh.json",
            "Column/ground.json",
            "Column/stages.json",
            "Column/report.html",
            "bin/" + pack.SOLVER,
        ):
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
                    [launcher, "--verify", "Column", dest],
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


def offline(folder, edge):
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
    if args.edge:
        offline(folder, args.edge.resolve())
    if args.rerun:
        args.rerun.mkdir()
        rerun(folder, args.rerun.resolve())
