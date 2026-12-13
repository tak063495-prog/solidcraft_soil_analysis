"""Offline checks on a generated slope snapshot, at desktop and phone widths."""

import argparse
import json
import sys
from pathlib import Path

from playwright.sync_api import sync_playwright

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "scripts"))
from slope_section import render


def verify(page, folder, screenshot):
    errors = []
    page.on("pageerror", lambda exc: errors.append(str(exc)))
    page.goto((folder / "index.html").as_uri())
    body = json.loads(page.locator("#data").text_content())
    assert render(body) == (folder / "index.html").read_text(encoding="utf8")
    summaries = json.loads((folder / "snapshots.json").read_bytes())
    if "milestones" in summaries:
        matches = summaries.pop("milestones")
        pending = summaries.pop("pending_percent")
        previous = 0.0
        for match, frame in zip(matches, body["frames"], strict=True):
            saved = frame["summary"]
            assert match["generation"] == saved["generation"]
            assert match["progress"] == saved["progress"]
            targets = match["targets_percent"]
            assert targets and targets == sorted(set(targets))
            assert previous < targets[0] / 100 <= targets[-1] / 100 <= saved["progress"]
            previous = saved["progress"]
        assert pending == sorted(set(pending))
        assert all(previous < p / 100 < 1 for p in pending)
    assert {
        **body["info"],
        "snapshots": [f["summary"] for f in body["frames"]],
    } == summaries
    assert not page.evaluate("document.documentElement.scrollWidth>innerWidth")
    assert page.locator("#table tr").count() == len(body["frames"])
    if screenshot:
        page.screenshot(path=screenshot / "desktop.png", full_page=True)
    for j, f in enumerate(body["frames"]):
        page.locator("#tabs button").nth(j).click()
        if f["summary"]["generation"] == "final":
            assert j == len(body["frames"]) - 1
            assert "全重力" in page.locator("#tabs button").nth(j).inner_text()
            assert "全重力" in page.locator("#where").inner_text()
            assert "全重力" in page.locator("#table tr").nth(j).inner_text()
            assert "第 final" not in page.locator("body").inner_text()
        elif f["summary"]["generation"] == "stopped":
            assert j == len(body["frames"]) - 1
            assert "停止前" in page.locator("#tabs button").nth(j).inner_text()
            assert "停止前" in page.locator("#where").inner_text()
            assert "停止前" in page.locator("#table tr").nth(j).inner_text()
            assert "全重力未達" in page.locator("header").inner_text()
            assert "第 stopped" not in page.locator("body").inner_text()
        for k in range(4):
            page.select_option("#field", value=str(k))
            page.locator("#peak").click()
            cell = int(page.locator("#cell").input_value())
            maximum = max(g[k] for g in f["fields"])
            assert f["fields"][cell][k] == maximum
            assert abs(
                float(page.locator("#value").inner_text().split()[0]) - maximum
            ) <= 1e-6 * abs(maximum)
            if k in (0, 1):
                assert cell == f["summary"][("peak", "growth")[k]]["element"]
        page.locator("#picker input").fill("0")
        page.locator("#picker input").press("Enter")
        assert page.locator("#cell").input_value() == "0"
    page.locator("#vectors").check()
    page.locator("#edges").check()
    page.locator("#lock").uncheck()
    page.select_option("#field", value="0")
    page.locator("#history button").first.click()
    assert page.locator("#arrows").inner_text()
    assert page.locator("#cell").input_value() == "0"
    assert page.locator("#tabs button").first.get_attribute("aria-pressed") == "true"
    page.set_viewport_size({"width": 375, "height": 844})
    page.wait_for_function(
        "canvas.width===Math.round(canvas.clientWidth*devicePixelRatio)"
    )
    assert not page.evaluate("document.documentElement.scrollWidth>innerWidth")
    # Click an actual polygon, with device-pixel scaling enabled.
    page.select_option("#zoom", value="8")
    x, y = page.evaluate(
        "shapes[10].map(i=>screen[i]).reduce((a,p)=>a.map((v,j)=>v+p[j]/shapes[10].length),[0,0])"
    )
    page.locator("#chart").click(position={"x": x, "y": y})
    assert page.locator("#cell").input_value() == "10"
    page.locator("#history button").last.click()
    assert page.locator("#cell").input_value() == "10"
    page.locator("#peak").click()
    assert (
        int(page.locator("#cell").input_value())
        == body["frames"][-1]["summary"]["peak"]["element"]
    )
    if screenshot:
        page.screenshot(path=screenshot / "phone.png", full_page=True)
    assert not errors, errors
    print("Checked", len(body["frames"]), "snapshots and all four fields.")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("browser", type=Path)
    parser.add_argument("folder", type=Path)
    parser.add_argument("--screenshots", type=Path)
    args = parser.parse_args()
    if not __debug__:
        raise RuntimeError("assertions required")
    with sync_playwright() as client:
        browser = client.chromium.launch(executable_path=args.browser, headless=True)
        page = browser.new_page(
            offline=True, viewport={"width": 1280, "height": 960}, device_scale_factor=2
        )
        verify(page, args.folder.resolve(), args.screenshots)
        browser.close()
