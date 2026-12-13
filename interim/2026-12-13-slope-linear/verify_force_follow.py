"""Check all slope diagnostics and the offline CSV in Edge."""

import argparse
from pathlib import Path

from force_follow_view import PAGE, bundle, render
from playwright.sync_api import sync_playwright


def verify(page, width, shots):
    errors = []
    page.on("pageerror", lambda e: errors.append(str(e)))
    page.set_viewport_size({"width": width, "height": 1000})
    page.goto(PAGE.as_uri())
    page.wait_for_selector("#p112")
    assert "1/112" in page.inner_text("#name")
    if shots:
        page.screenshot(path=shots / f"slope-local-{width}.png", full_page=True)
    data = bundle()
    for i, row in enumerate(data["rows"]):
        target = "#p" + str(row["divisor"])
        page.click(target)
        assert page.get_attribute(target, "aria-pressed") == "true"
        assert page.is_disabled("#back") == (i == 0)
        assert page.is_disabled("#forward") == (i == 4)
        values = page.locator("#values b").all_inner_texts()
        for k, v in zip(("independent", "before", "after"), values, strict=True):
            if row[k] is None:
                assert v == "未計算"
            else:
                assert abs(float(v) / row[k] - 1) < 1e-6
        assert not page.evaluate("document.documentElement.scrollWidth>innerWidth")
    page.click("#back")
    assert "ここで停止" in page.inner_text("#result")
    page.click("#forward")
    assert "到達していない" in page.inner_text("#result")
    page.click("summary")
    assert not page.evaluate("document.documentElement.scrollWidth>innerWidth")
    with page.expect_download() as download:
        page.click("#csv")
    assert download.value.path().read_bytes() == data["csv"].encode()
    assert not errors, errors
    print(width, "ok")


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("browser", type=Path)
    cli.add_argument("--shots", type=Path)
    args = cli.parse_args()
    if not __debug__ or PAGE.read_bytes() != render():
        raise ValueError("assertions and current page required")
    with sync_playwright() as p:
        browser = p.chromium.launch(executable_path=args.browser, headless=True)
        for w in (1280, 820, 375, 320):
            page = browser.new_page(offline=True)
            verify(page, w, args.shots)
            page.close()
        browser.close()
