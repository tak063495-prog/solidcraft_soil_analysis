"""Offline export checks for running, failed, grouped and multi-sweep records."""

import argparse
import csv
import json
import sys
import tempfile
from pathlib import Path

from playwright.sync_api import sync_playwright

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
sys.path.insert(0, str(ROOT / "tools"))
from inspect_stage_progress import render


def number(cell):
    return float(cell) if cell else None


def check_rows(records, data, first, last):
    assert len(records[0]) == 18 and all(len(r) == 18 for r in records)
    it = iter(records[1:])
    for k in range(first, last + 1):
        trial = data["trials"][k - 1]
        tol = data["limits"]["force" if trial["stageIndex"] else "geostatic"]

        def row(kind, k=k, trial=trial, tol=tol):
            r = next(it)
            assert int(r[0]) == k and int(r[1]) == trial["stageIndex"]
            assert number(r[3]) == trial["start"] and number(r[4]) == trial["target"]
            assert number(r[5]) == tol and r[6] == kind
            return r[7:]

        trial_row = row("試行の判定値")
        verdict = (
            (None, None)
            if trial["tag"] == "open"
            else (trial["iteration"], trial["force"])
        )
        assert tuple(map(number, trial_row[2:4])) == verdict
        for i, sweep in enumerate(trial["sweeps"], 1):
            for j, step in enumerate(sweep["steps"]):
                r = row("Newton")
                assert list(map(number, r[:7])) == [
                    i,
                    sweep["target"],
                    j,
                    step["force"],
                    step.get("volume"),
                    step.get("pressure"),
                    step["partitions"],
                ]
                assert bool(r[7]) == bool(step.get("partitionRestart"))
                assert not any(r[8:])
                for q, linear in enumerate(step["solves"], 1):
                    r = row("線形求解")
                    assert list(map(number, r[:3])) == [i, sweep["target"], j]
                    assert not any(r[3:8])
                    assert list(map(number, r[8:])) == [
                        q,
                        linear["iterations"],
                        linear["residual"],
                    ]
        if trial["tag"] == "gmres":
            r = row("GMRES 上限")
            failure = trial.get("failedLinear") or {}
            assert not any(r[:9])
            assert list(map(number, r[9:])) == [
                failure.get("iterations"),
                failure.get("residual"),
            ]
    assert next(it, None) is None


def save(page, control, data, first, last):
    with page.expect_download() as event:
        page.locator("#" + control).click()
    path = event.value.path()
    assert path.read_bytes().startswith(b"\xef\xbb\xbf")
    with path.open(encoding="utf-8-sig", newline="") as stream:
        rows = list(csv.reader(stream))
    check_rows(rows, data, first, last)


def verify(page, file):
    errors = []
    page.on("pageerror", lambda error: errors.append(str(error)))
    page.goto(file.as_uri())
    data = json.loads(page.locator("#model").text_content())
    assert file.read_bytes() == render(data)
    n = len(data["trials"])
    candidates = {1, n}
    if data["retryGroups"]:
        candidates.add(data["retryGroups"][-1]["first"])
    for number in sorted(candidates):
        page.locator("#number").fill(str(number))
        page.locator("#number").press("Enter")
        page.wait_for_function(
            "i => document.getElementById('stage').textContent.startsWith('試行 '+i+'　')",
            arg=number,
        )
        trial = data["trials"][number - 1]
        sweeps = trial["sweeps"]
        if (
            len(sweeps) == 1
            and sweeps[0]["target"] == trial["target"]
            and sweeps[0]["steps"]
        ):
            steps = sweeps[0]["steps"]
            index = min(range(len(steps)), key=lambda j: steps[j]["force"])
            assert f"Newton {index}）" in page.locator("#bestObserved").inner_text()
            assert page.locator("#steps .minimum").count() == 1
            assert (
                page.locator("#steps tr").nth(index).get_attribute("class") == "minimum"
            )
        else:
            assert page.locator("#bestObserved").is_hidden()
            assert page.locator("#steps .minimum").count() == 0
        save(page, "saveTrial", data, number, number)
        group = next(
            (x for x in data["retryGroups"] if x["first"] <= number <= x["last"]), None
        )
        if group:
            save(page, "saveGroup", data, group["first"], group["last"])
        else:
            assert page.locator("#saveGroup").is_hidden()
        assert page.evaluate("document.documentElement.scrollWidth<=innerWidth")
    assert not errors, errors
    return data


def synthetic(data, folder):
    t = data["trials"][0]
    t.update(
        stage="=unexpected()",
        start=None,
        tag="gmres",
        failedLinear=None,
        reason="=ignored()",
        force=None,
        iteration=None,
    )
    step = {
        "force": 1.0,
        "partitions": 2,
        "volume": 0.0,
        "pressure": 1.1e-7,
        "solves": [
            {"method": "=ignored()", "iterations": 10, "residual": 1e-12},
            {"method": "b", "iterations": 11, "residual": 8e-13},
        ],
    }
    t["sweeps"] = [
        {"target": t["target"] / 2, "steps": [step]},
        {
            "target": t["target"],
            "steps": [
                step,
                {**step, "force": 0.0, "partitionRestart": "retain", "solves": []},
            ],
        },
    ]
    data.update(trials=[t], retryGroups=[])
    file = folder / "sweeps.html"
    file.write_bytes(render(data))
    return file


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("browser", type=Path)
    cli.add_argument("--extra", type=Path)
    args = cli.parse_args()
    if not __debug__:
        raise ValueError("assertions required")
    with sync_playwright() as pw, tempfile.TemporaryDirectory() as temp:
        browser = pw.chromium.launch(executable_path=args.browser, headless=True)
        for width in (1280, 375):
            page = browser.new_page(
                viewport={"width": width, "height": 920}, offline=True
            )
            view = verify(page, ROOT / "docs/stage-progress-slope.html")
            verify(page, synthetic(view, Path(temp)))
            for case in ("aitken-72", "stop-66"):
                verify(page, HERE / case / "progress.html")
            if args.extra:
                verify(page, args.extra.resolve())
            page.close()
            print(width, "verified trial and retry CSVs", flush=True)
        browser.close()
