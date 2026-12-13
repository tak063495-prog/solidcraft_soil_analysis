"""Test all open-interval maps and every value of the offline CSV export."""

import argparse
import csv
from pathlib import Path

import numpy as np
from open_view import PAGE, ROOT, SCALE, payload, render, triangles
from playwright.sync_api import sync_playwright


def verify(page, width, shots, fields, arrays):
    errors = []
    page.on("pageerror", lambda e: errors.append(str(e)))
    page.set_viewport_size({"width": width, "height": 1020})
    page.goto(PAGE.as_uri())
    if shots:
        page.screenshot(path=shots / f"open-{width}.png", full_page=True)

    def layout():
        assert not errors, errors
        assert not page.evaluate("document.documentElement.scrollWidth>innerWidth")

    layout()
    xy = triangles() / 64
    for key, entry in fields.items():
        side, a, b, period = key.split("_")
        page.select_option("#side", side)
        page.select_option("#pair", a + "_" + b)
        page.select_option("#period", period)
        assert (
            page.inner_text("#ratio") == f"{entry['relative_l2_upper_ppb'] / 1e7:.7f}%"
        )
        data = arrays[key]
        lengths = np.linalg.norm(data.astype(float), axis=1)
        top = int(np.argmax(lengths))
        assert int(page.input_value("#point")) == top + 1
        page.fill("#point", "6654")
        page.locator("#point").press("Tab")
        assert page.input_value("#point") == "6654"
        assert (
            abs(
                float(page.inner_text("#norm").split()[0]) - lengths[6653] * 1e6 / SCALE
            )
            < 1.01e-6
        )
        page.click("#max")
        assert int(page.input_value("#point")) == top + 1
        layout()
        if width == 1280:
            with page.expect_download() as wait:
                page.click("#csv")
            file = wait.value
            assert file.suggested_filename == "C02_" + key + ".csv"
            with file.path().open(encoding="utf8", newline="") as f:
                reader = csv.reader(f)
                assert len(next(reader)) == 10
                output = np.array(list(reader), float)
            assert output.shape == (8192, 10)
            np.testing.assert_array_equal(output[:, 0], np.arange(1, 8193))
            np.testing.assert_array_equal(output[:, 1:7], xy.reshape(8192, 6))
            np.testing.assert_array_equal(output[:, 7:9], data)
            error = output[:, 9] - lengths * 1e6 / SCALE
            assert error.min() >= -1e-14 and error.max() < 1.01e-6
    target = page.locator("#map")
    target.scroll_into_view_if_needed()
    box = target.bounding_box()
    for i in (335, 6131):
        x, y = xy[i].mean(axis=0)
        target.click(
            position={
                "x": box["width"] * (2 + 64 * x) / 68,
                "y": box["height"] * (66 - 64 * y) / 68,
            }
        )
        assert int(page.input_value("#point")) == i + 1
    page.locator("summary").click()
    layout()
    print(width, "verified", flush=True)


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("browser", type=Path)
    cli.add_argument("--shots", type=Path)
    args = cli.parse_args()
    if not __debug__ or PAGE.read_bytes() != render():
        raise ValueError("need assertions and current archive")
    fields = payload()["fields"]
    with (
        sync_playwright() as p,
        np.load(ROOT / "open-field-6.npz", allow_pickle=False) as arrays,
    ):
        browser = p.chromium.launch(executable_path=args.browser, headless=True)
        for w in [1280, 820, 375, 320]:
            page = browser.new_page(offline=True)
            verify(page, w, args.shots, fields, arrays)
            page.close()
        browser.close()
