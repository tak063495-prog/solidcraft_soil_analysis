"""Offline route report smoke test and complete CSV round-trip in Chromium."""

import argparse
import csv
from pathlib import Path

import numpy as np
from playwright.sync_api import sync_playwright
from route_report import COUNT, GRID, PAGE, STAGES, bundle, render
from test_route_report import saved, series


def download(page, button, expected):
    with page.expect_download() as wait:
        page.locator("#" + button).click()
    file = wait.value
    assert file.suggested_filename == expected
    return file.path()


def csv_check(file, data):
    with file.open(encoding="utf8", newline="") as stream:
        lines = csv.reader(stream)
        assert len(next(lines)) == 15
        for r in data["routes"]:
            for z in r["levels"]:
                values, counts = series(z)
                out = []
                for i in range(COUNT):
                    row = next(lines)
                    stage, index = divmod(i, GRID)
                    assert row[:5] == [
                        r["id"],
                        str(z["n"]),
                        STAGES[stage],
                        str(index + 1),
                        str(GRID),
                    ]
                    out.append([float(x) for x in row[5:]])
                np.testing.assert_array_equal(
                    np.asarray(out), np.column_stack((values, counts))
                )
        assert next(lines, None) is None


def verify(page, data, width, screenshots):
    errors = []
    page.on("pageerror", lambda e: errors.append(str(e)))
    page.set_viewport_size({"width": width, "height": 1020})
    page.goto(PAGE.as_uri())

    def layout():
        assert not page.evaluate("document.documentElement.scrollWidth>innerWidth")
        assert not page.locator("#failure").is_visible()
        assert not errors, errors

    def numbers():
        return list(map(float, page.locator("#legend b").all_text_contents()))

    layout()
    assert numbers() == [32, 24, 10, 10]
    assert page.locator("#plot polyline").count() == 4
    if screenshots:
        page.screenshot(path=screenshots / f"routes-{width}.png", full_page=True)
    for i, r in enumerate(data["routes"]):
        page.locator("#routes button").nth(i).click()
        assert numbers()[i] == r["closing"]["contact_counts"][0]
        assert (
            str(r["closing"]["first"]) + " / 256" in page.locator("#point").inner_text()
        )
        if width == 1280:
            for k, z in enumerate(r["levels"]):
                page.select_option("#level", index=k)
                assert (
                    download(page, "input", z["file"]).read_bytes()
                    == z["input"].encode()
                )
    page.click("#entire")
    page.locator("#pos").press("End")
    assert "256 / 256" in page.locator("#point").inner_text()
    assert page.locator("#next").is_disabled()
    page.locator("#pos").press("Home")
    assert page.locator("#back").is_disabled()
    page.click("#next")
    assert "2 / 256" in page.locator("#point").inner_text()
    page.select_option("#stage", value="4")
    assert page.locator("#pos").input_value() == str(4 * GRID + 1)
    page.click("#focus")
    page.select_option("#mode", index=1)
    assert numbers() == [10] * 3
    page.select_option("#mode", index=2)
    assert numbers() == [0] * 2
    page.select_option("#metric", index=2)
    three = [series(z)[0][3 * GRID + 235, 2] for z in data["routes"][-1]["levels"]]
    np.testing.assert_allclose(numbers(), np.array(three[:2]) - three[-1], rtol=1e-3)
    assert page.locator("#plot polyline").count() == 2
    assert page.locator("#values tbody tr").count() == 3
    assert (
        page.locator("#scores tbody tr")
        .last.locator("td")
        .nth(3)
        .inner_text()
        .startswith("0.05793")
    )
    page.select_option("#scope", index=7)
    page.select_option("#field", index=20)
    assert page.locator("#scores tbody tr.active td").all_text_contents()[:2] == [
        "0",
        "0",
    ]
    layout()
    if width == 1280:
        assert (
            download(page, "cases", "cases.csv").read_bytes() == bundle()["cases.csv"]
        )
        csv_check(download(page, "csv", "c01-4-routes.csv"), data)
    layout()
    print(width, "verified")


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("browser", type=Path)
    cli.add_argument("--screenshots", type=Path)
    args = cli.parse_args()
    if not __debug__:
        raise RuntimeError("assertions required")
    data = saved()
    assert PAGE.read_bytes() == render(data)
    with sync_playwright() as p:
        browser = p.chromium.launch(executable_path=args.browser, headless=True)
        for width in (1280, 820, 375):
            page = browser.new_page(offline=True)
            verify(page, data, width, args.screenshots)
            page.close()
        browser.close()
