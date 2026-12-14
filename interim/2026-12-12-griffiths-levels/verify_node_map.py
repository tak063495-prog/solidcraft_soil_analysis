"""Check every exported coordinate and keyboard controls in an offline browser."""

import argparse
import csv
import math
from pathlib import Path

import numpy as np
from node_map import HERE, collect, render
from playwright.sync_api import sync_playwright


def check(page, width, data, path):
    errors = []
    page.on("pageerror", lambda e: errors.append(str(e)))
    page.set_viewport_size({"width": width, "height": 940})
    page.goto(path.as_uri())
    assert not page.evaluate("document.documentElement.scrollWidth>innerWidth")
    assert page.locator("#dots circle").count() == 661
    assert page.locator(".plot").evaluate("e=>e.scrollWidth<=e.clientWidth+1")
    b = np.array(data["reference"])
    for k, case in enumerate(data["cases"]):
        page.select_option("#level", value=str(k))
        assert page.locator("#verdict").get_attribute("class") == case["verdict"]
        assert (
            page.locator("#score").inner_text()
            == f"{max(case['depthScores']) * 100:.3f}%"
        )
        native = np.array(case["fields"])
        change = native - b
        peak = np.linalg.norm(b, axis=-1).max()
        differences = np.linalg.norm(native[:, None] - native[None, :], axis=-1)
        first, second, at = np.unravel_index(differences.argmax(), differences.shape)
        for key, value, limit in [
            ("spread", differences.max() / peak, 0.01),
            ("peakError", np.linalg.norm(change, axis=-1).max() / peak, 0.1),
        ]:
            badge = page.locator("#" + key)
            assert f"{value * 100:.3f}%" in badge.inner_text()
            assert badge.get_attribute("class") == (
                "pass" if value <= limit else "fail"
            )
        assert (
            f"{differences.max() * 1000:.4f} mm" in page.locator("#pair").inner_text()
        )
        for j, d in enumerate(dict.fromkeys((first, second))):
            page.locator("#pair button").nth(j).click()
            assert int(page.locator("#node").input_value()) == at + 1
            assert (
                page.locator("#depths button").nth(int(d)).get_attribute("aria-pressed")
                == "true"
            )
            assert page.locator("#metric").input_value() == "native"
        assert not page.evaluate("document.documentElement.scrollWidth>innerWidth")
        for d, v in enumerate(native):
            page.locator("#depths button").nth(d).click()
            assert page.locator("#depths button[aria-pressed=true]").count() == 1
            for metric, values in (
                ("delta", np.linalg.norm(change[d], axis=1)),
                ("x", change[d, :, 0]),
                ("z", change[d, :, 1]),
                ("native", np.linalg.norm(v, axis=1)),
                ("base", np.linalg.norm(b, axis=1)),
            ):
                page.select_option("#metric", value=metric)
                page.locator("#max").click()
                i = int(np.argmax(np.abs(values)))
                assert int(page.locator("#node").input_value()) == i + 1
                scores = page.locator("#values td").all_text_contents()
                for q, pair in enumerate([b[i], v[i], change[d, i]]):
                    np.testing.assert_allclose(
                        np.array(scores[3 * q : 3 * q + 3], float),
                        np.array([*pair, math.hypot(*pair)]) * 1000,
                        atol=0.0000051,
                        rtol=0,
                    )
        page.locator("#top button").first.click()
        assert int(page.locator("#node").input_value()) == case["rank"][0] + 1
        page.locator("#zoom").click()
        assert page.locator(".plot").evaluate("""e=>{
            const r=e.getBoundingClientRect(),c=document.querySelector('#target').getBoundingClientRect();
            return e.scrollWidth>e.clientWidth && c.left>=r.left && c.right<=r.right
        }""")
        page.locator("#zoom").click()
        page.locator("#map").focus()
        page.keyboard.press("ArrowLeft")
        assert int(page.locator("#node").input_value()) != case["rank"][0] + 1
        page.locator("#node").fill("661")
        page.locator("#node").press("Tab")
        assert page.locator("#next").is_disabled()
        with page.expect_download() as download:
            page.locator("#csv").click()
        with download.value.path().open(encoding="utf8", newline="") as f:
            exported = list(csv.reader(f))
        assert len(exported) == 1984 and len(exported[0]) == 11
        rows = np.asarray(exported[1:], float).reshape(3, 661, 11)
        for d, depth in enumerate(data["depths"]):
            expected = np.column_stack(
                [
                    np.arange(1, 662),
                    data["xy"],
                    np.full(661, float(depth)),
                    b * 1000,
                    native[d] * 1000,
                    change[d] * 1000,
                    np.linalg.norm(change[d], axis=1) * 1000,
                ]
            )
            np.testing.assert_allclose(rows[d], expected, rtol=1e-14, atol=1e-15)
    assert not errors, errors
    print(width, "verified all node and depth values")


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("browser", type=Path)
    cli.add_argument("--html", type=Path, default=HERE / "xy1-map.html")
    cli.add_argument("--levels", type=Path, nargs="+", default=[HERE / "xy1-ny1"])
    args = cli.parse_args()
    if not __debug__:
        raise RuntimeError("enable assertions")
    path = args.html.resolve(strict=True)
    data = collect(args.levels)
    assert render(data) == path.read_bytes()
    with sync_playwright() as runtime:
        browser = runtime.chromium.launch(headless=True, executable_path=args.browser)
        for width in (1280, 375):
            page = browser.new_page(offline=True)
            check(page, width, data, path)
            page.close()
        browser.close()
