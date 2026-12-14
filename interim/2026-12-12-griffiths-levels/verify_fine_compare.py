"""Exercise the two maps, common selection and every CSV record with the network off."""

import argparse
import csv
from pathlib import Path

from fine_compare import VIEW, compare, render
from playwright.sync_api import sync_playwright


def inspect(page, rows, width, preview):
    page.goto(VIEW.resolve().as_uri())
    assert page.input_value("#pick") == "157"
    assert page.inner_text("#state0") == "1% 超"
    assert page.inner_text("#state1") == "1% 以内"
    assert "218.189" in page.inner_text("#value0")
    assert "117.300" in page.inner_text("#value1")
    assert "0.9428%" in page.inner_text("#scores")
    if preview:
        page.screenshot(path=preview / f"compare-{width}.png", full_page=True)
    for j, number in enumerate((159, 123)):
        if j:
            page.select_option("#range", "all")
            page.select_option("#metric", "0")
        row = rows[number - 1]
        x = sum(row[:6:2]) / 240
        z = sum(row[1:6:2]) / 240
        canvas = page.locator("#v" + str(j))
        w, h = canvas.evaluate("el=>[el.clientWidth,el.clientHeight]")
        a, b = (0, 10) if j else (24, 4)
        canvas.click(
            position={
                "x": 24 + (w - 38) * (x - a) / (32 - a),
                "y": h - 21 - (h - 33) * z / b,
            }
        )
        assert page.input_value("#pick") == str(number)
        for k in (0, 1):
            assert (
                page.inner_text("#value" + str(k))
                == f"{row[7 - j + 3 * k] / 1e6:.3f} µm"
            )
    page.locator("#prev").click()
    assert page.input_value("#pick") == "122"
    page.locator("#next").click()
    assert page.input_value("#pick") == "123"
    for text, expected in [("0", 1), ("1800", 1600)]:
        page.fill("#pick", text)
        page.press("#pick", "Tab")
        assert page.input_value("#pick") == str(expected)
    page.locator("#peak").click()
    assert page.input_value("#range") == "foot"
    assert page.input_value("#pick") == "157"
    page.locator("summary").click()
    assert page.evaluate("document.documentElement.scrollWidth<=innerWidth")
    with page.expect_download() as d:
        page.locator("#csv").click()
    with d.value.path().open(encoding="utf-8-sig", newline="") as f:
        header, *records = csv.reader(f)
    assert len(header) == 13 and len(records) == len(rows) == 1600
    labels = ["1% 以内", "保留", "1% 超"]
    for i, (r, v) in enumerate(zip(records, rows, strict=True), 1):
        assert int(r[0]) == i and len(r) == 13
        assert [float(x) for x in r[1:7]] == [x / 80 for x in v[:6]]
        for j in (7, 10):
            assert list(map(int, r[j : j + 2])) == v[j - 1 : j + 1]
            assert r[j + 2] == labels[v[j + 1]]
    print(width, "both maps and all 1600 CSV records OK", flush=True)


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("edge", type=Path)
    cli.add_argument("--preview", type=Path)
    args = cli.parse_args()
    if not __debug__:
        cli.error("assertions required")
    summary, records = compare()
    assert VIEW.read_bytes() == render(summary, records)
    problems = []
    with sync_playwright() as driver:
        browser = driver.chromium.launch(executable_path=args.edge, headless=True)
        for width in (1280, 375, 320):
            page = browser.new_page(
                viewport={"width": width, "height": 850},
                device_scale_factor=2 if width == 375 else 1,
                offline=True,
            )
            page.on("pageerror", lambda error: problems.append(str(error)))
            page.on(
                "request",
                lambda req: (
                    problems.append(req.url)
                    if not req.url.startswith("file:")
                    else None
                ),
            )
            page.set_default_timeout(5000)
            inspect(page, records, width, args.preview)
            page.close()
        browser.close()
    assert not problems, problems
