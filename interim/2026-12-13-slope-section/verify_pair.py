"""Exercise the fixed-load slope comparison in an offline Chromium browser."""

import argparse
import csv
import json
import math
from pathlib import Path

from playwright.sync_api import sync_playwright

REPORT = Path(__file__).resolve().with_name("pair-70.html")


def verify(browser, width, density, capture, report=REPORT):
    page = browser.new_page(
        viewport={"width": width, "height": 900},
        device_scale_factor=density,
        offline=True,
    )
    errors = []
    page.on("pageerror", lambda e: errors.append(str(e)))
    page.goto(report.as_uri())
    data = json.loads(page.locator("#data").text_content())
    assert data["summary"] == json.loads(report.with_suffix(".json").read_bytes())
    peaks = data["peaks"]
    fields = [p[0] for p in peaks] + [data["changed"]]
    summary = data["summary"]
    assert sum(fields[-1]) == summary["last_return_differences"]["count"]
    assert all(len(values) == 4800 for values in fields)
    initial = summary["plastic_microstrain"]["largest_difference"]["element"]
    assert page.locator("#element").input_value() == str(initial)
    if report == REPORT:
        assert sum(fields[-1]) == 129 and initial == 2623
    if capture:
        page.screenshot(path=str(capture / f"pair-{width}.png"))
    for index, values in enumerate(fields):
        page.locator("#fields button").nth(index).click()
        page.locator("#peak").click()
        k = values.index(max(values))
        assert page.locator("#element").input_value() == str(k)
        assert math.isclose(
            float(page.locator("#metric").inner_text().split()[0]),
            values[k],
            rel_tol=1e-5,
        )
        if index < 3:
            assert page.locator("#point").inner_text().endswith(str(peaks[index][1][k]))
        for zoom in ("2", "4", "8", "1"):
            page.select_option("#zoom", zoom)
            assert page.locator("#element").input_value() == str(k)
    page.locator("#element").fill("0")
    page.locator("#element").press("Enter")
    assert page.locator("#element").input_value() == "0"
    # Select an interior point computed from the known XZ mesh section.
    view = data["view"]
    nodes = {k: (x, z) for k, x, z in view["nodes"]}
    x, z = zip(*nodes.values(), strict=True)
    ax, az = (min(x) + max(x)) / 2, (min(z) + max(z)) / 2
    k = 2623
    cell = [nodes[v] for v in view["polygons"][k]]
    mx, mz = [sum(axis) / len(cell) for axis in zip(*cell, strict=True)]
    canvas = page.locator("#plot")
    w, h = canvas.evaluate("c=>[c.clientWidth,c.clientHeight]")
    scale = min((w - 24) / (max(x) - min(x)), (h - 54) / (max(z) - min(z)))
    canvas.click(
        position={"x": w / 2 + (mx - ax) * scale, "y": h / 2 - (mz - az) * scale}
    )
    assert page.locator("#element").input_value() == str(k)
    with page.expect_download() as pending:
        page.locator("#export").click()
    download = pending.value
    assert download.suggested_filename == "slope-differences.csv"
    with download.path().open(newline="", encoding="utf8") as f:
        reader = csv.reader(f)
        assert len(next(reader)) == 8
        for i, (row, n) in enumerate(zip(reader, fields[-1], strict=True)):
            assert list(map(float, row)) == [i, *[a[i] for p in peaks for a in p], n]
    assert page.evaluate("document.documentElement.scrollWidth<=innerWidth")
    assert not errors, errors
    print("verified", width, density)
    page.close()


def verify_series(browser, width, density, report):
    page = browser.new_page(
        viewport={"width": width, "height": 900},
        device_scale_factor=density,
        offline=True,
    )
    errors = []
    page.on("pageerror", lambda e: errors.append(str(e)))
    page.goto(report.as_uri())
    data = json.loads(page.locator("#data").text_content())
    frames = [data, *data["later"]]
    buttons = page.locator("#loads button")
    assert buttons.count() == len(frames)
    assert buttons.last.get_attribute("aria-pressed") == "true"
    page.select_option("#zoom", "4")
    limits = {}
    for k, frame in enumerate(frames):
        selected = page.locator("#element").input_value()
        buttons.nth(k).click()
        assert buttons.nth(k).get_attribute("aria-pressed") == "true"
        assert page.locator("#element").input_value() == selected
        assert page.locator("#zoom").input_value() == "4"
        assert json.loads(page.locator("#source").text_content()) == frame["summary"]
        assert page.locator("#conditions tr").count() == 2
        assert page.locator("#overall tr").count() == 3
        arrays = [a[0] for a in frame["peaks"]] + [frame["changed"]]
        for j, values in enumerate(arrays):
            page.locator("#fields button").nth(j).click()
            page.locator("#peak").click()
            assert int(page.locator("#element").input_value()) == values.index(
                max(values)
            )
            assert math.isclose(
                float(page.locator("#metric").inner_text().split()[0]),
                max(values),
                rel_tol=1e-5,
            )
            scale = page.locator("#scale").inner_text()
            assert scale == limits.setdefault(j, scale)
        with page.expect_download() as pending:
            page.locator("#export").click()
        download = pending.value
        assert (
            download.suggested_filename
            == "slope-differences-" + buttons.nth(k).inner_text().rstrip("%") + ".csv"
        )
        with download.path().open(newline="", encoding="utf8") as stream:
            rows = csv.reader(stream)
            assert len(next(rows)) == 8
            for i, (row, n) in enumerate(zip(rows, frame["changed"], strict=True)):
                assert list(map(float, row)) == [
                    i,
                    *[a[i] for p in frame["peaks"] for a in p],
                    n,
                ]
        assert page.evaluate("document.documentElement.scrollWidth <= innerWidth")
    assert not errors, errors
    print("series", width, len(frames), flush=True)
    page.close()


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("browser")
    parser.add_argument("--capture", type=Path)
    parser.add_argument("--report", type=Path, default=REPORT)
    parser.add_argument("--series", type=Path)
    args = parser.parse_args()
    with sync_playwright() as p:
        browser = p.chromium.launch(executable_path=args.browser, headless=True)
        for width, density in ((1280, 1), (375, 2)):
            verify(browser, width, density, args.capture, args.report.resolve())
            if args.series:
                verify_series(browser, width, density, args.series.resolve())
        browser.close()
