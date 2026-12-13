"""Exercise offline JOINT energy maps, selected surfaces and full-precision CSV."""

import argparse
import csv
import json
import math
import sys
import tempfile
from pathlib import Path

from playwright.sync_api import sync_playwright

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "tools"))
from export_joint_review import TEMPLATE

FIELDS = ("plastic", "numerical", "elastic", "installed", "work")


def expected(frame, prior, points):
    live = [i for i in points if "plastic" in frame[i]]
    area = math.fsum(points[i]["weight"] for i in live)
    if not live:
        return [area] + [None] * 6
    sums = [
        math.fsum(frame[i][key] * points[i]["weight"] for i in live) for key in FIELDS
    ]
    increase = None
    if (
        prior
        and [i for i in points if "plastic" in prior[i]] == live
        and all(frame[i].get("generation") == prior[i].get("generation") for i in live)
    ):
        increase = math.fsum(
            (frame[i]["plastic"] - prior[i]["plastic"]) * points[i]["weight"]
            for i in live
        )
    return [area, sums[0], increase, *sums[1:]]


def check(page, file, split):
    errors = []
    page.on("pageerror", lambda exc: errors.append(str(exc)))
    page.goto(file.as_uri())
    data = json.loads(page.locator("#source").text_content())
    assert data["energy"] and len(data["points"]) == 32
    if split:
        page.locator("#joint").select_option("1")
    ids = {i: p for i, p in enumerate(data["points"]) if not split or p["face"] == 1}
    if split:
        assert len(ids) == 16
    history = data["frames"]
    tables = page.locator("#energyRows tr")
    assert tables.count() == len(history)
    for key in ("plastic", "work", "numerical", "elastic"):
        page.locator("#field").select_option(key)
        assert page.locator("#energyBox").evaluate("e=>e.open")
        assert "J/m²" in page.locator("#chartTitle").inner_text()
        assert "面積積分 (J)" in page.locator("#summary").inner_text()
    page.locator("#field").select_option("plastic")
    page.locator("#tableBox summary").click()
    page.locator("#tbody tr").last.wait_for(state="attached", timeout=2500)
    assert page.locator("#tbody tr").count() == len(ids)
    with page.expect_download() as pending:
        page.locator("#energyCSV").click()
    with pending.value.path().open(encoding="utf8", newline="") as f:
        header, *rows = csv.reader(f)
    assert header == [
        "frame",
        "active_area_m2",
        "plastic_dissipation_j",
        "plastic_increment_j",
        "numerical_dissipation_j",
        "elastic_energy_j",
        "installed_energy_j",
        "endpoint_work_j",
    ]
    last = None
    for i, (row, frame) in enumerate(zip(rows, history, strict=True)):
        assert len(row) == 8 and int(row[0]) == i + 1
        values = frame["values"]
        target = expected(values, last, ids)
        for value, printed in zip(target, row[1:], strict=True):
            if value is None:
                assert printed == ""
            else:
                assert math.isclose(value, float(printed), rel_tol=1e-12, abs_tol=1e-14)
        tables.nth(i).locator("button").click()
        assert page.locator("#frame").input_value() == str(i)
        assert tables.nth(i).evaluate("e=>e.classList.contains('selected')")
        total = page.locator("#summary b").nth(-2).text_content()
        if target[1] is None:
            assert total == "—"
        else:
            assert math.isclose(float(total), target[1], rel_tol=5e-4, abs_tol=5.01e-7)
        assert not page.evaluate("document.documentElement.scrollWidth > innerWidth")
        last = values
    assert not errors, errors
    print(
        file.name, page.viewport_size["width"], len(ids), "points", len(rows), "frames"
    )


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("edge", type=Path)
    args = parser.parse_args()
    docs = ROOT / "docs"
    wet = docs / "joint-review-cycle.html"
    birth = docs / "joint-review-rebirth.html"
    with tempfile.TemporaryDirectory() as folder, sync_playwright() as driver:
        # A UI-only split of the two original faces to check selection changes.
        prefix, suffix = TEMPLATE.read_text(encoding="utf8").split("__JOINT_RESULT__")
        raw = wet.read_text(encoding="utf8")
        assert raw.startswith(prefix) and raw.endswith(suffix)
        data = json.loads(raw[len(prefix) : -len(suffix)])
        for p in data["points"]:
            p["joint"] = "face-" + str(p["face"])
        data["faces"] = []
        sample = Path(folder) / "two-selections.html"
        sample.write_text(
            prefix + json.dumps(data).replace("<", "\\u003c") + suffix, encoding="utf8"
        )
        browser = driver.chromium.launch(executable_path=args.edge, headless=True)
        for path in (wet, birth, sample):
            for width in (1280, 375):
                page = browser.new_page(
                    viewport={"width": width, "height": 860}, offline=True
                )
                check(page, path, path == sample)
                page.close()
        browser.close()


if __name__ == "__main__":
    main()
