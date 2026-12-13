"""Exercise the saved candidate viewer and compare every central node in every CSV."""

import argparse
import csv
import json
from pathlib import Path

import numpy as np
from correction_view import DATA
from playwright.sync_api import sync_playwright


def verify(page, shots, width):
    errors = []
    page.on("pageerror", lambda exc: errors.append(str(exc)))
    page.goto((DATA / "index.html").as_uri())
    data = json.loads(page.locator("#data").text_content())
    nodes = np.array(data["nodes"])
    assert len(nodes) == 3321 and len(data["faces"]) == 4800
    assert page.locator("#node").input_value() == "5657"
    if shots:
        page.screenshot(path=shots / f"directions-{width}.png", full_page=True)
    page.locator("#view").click()
    picked = page.locator("#node").input_value()
    assert picked != "5657"
    for i, frame in enumerate(data["frames"]):
        page.locator("#case").select_option(index=i)
        assert page.locator("#node").input_value() == picked
        row = data["rows"][frame["key"]]
        assert f"{row['cosine_to_first']:.8f}" in page.locator("#cos").inner_text()
        page.locator("#uniform").uncheck()
        assert f"{row['max_norm_m'] * 1000:.5f}" in page.locator("#scale").inner_text()
        page.locator("#arrows").uncheck()
        page.locator("#uniform").check()
        page.locator("#arrows").check()
        assert page.evaluate("document.documentElement.scrollWidth<=innerWidth")
        with page.expect_download() as saved:
            page.locator("#csv").click()
        with saved.value.path().open(encoding="utf-8-sig", newline="") as file:
            rows = list(csv.reader(file))
        assert len(rows) == 3322
        a = np.array(rows[1:], dtype=float)
        np.testing.assert_array_equal(a[:, [0, 1, 3]], nodes)
        np.testing.assert_array_equal(a[:, 2], 0.5)
        np.testing.assert_array_equal(a[:, 4:6], frame["u"])
        np.testing.assert_allclose(
            a[:, -1], np.linalg.norm(a[:, 4:6], axis=1), rtol=1e-15, atol=0.0
        )
    page.locator("#node").fill("0")
    page.locator("#node").press("Enter")
    assert "指定" in page.locator("#info").inner_text()
    page.locator("#top").click()
    assert "節点 5657" in page.locator("#info").inner_text()
    assert not errors, errors
    print(width, "all four direction maps and CSV files verified")


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("browser", type=Path)
    cli.add_argument("--shots", type=Path)
    args = cli.parse_args()
    if not __debug__:
        raise ValueError("assertions required")
    with sync_playwright() as p:
        browser = p.chromium.launch(headless=True, executable_path=args.browser)
        for width in (1280, 375):
            page = browser.new_page(
                offline=True, viewport={"width": width, "height": 850}
            )
            verify(page, args.shots, width)
            page.close()
        browser.close()
