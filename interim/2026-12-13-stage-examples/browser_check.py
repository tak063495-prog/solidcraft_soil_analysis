"""Optional local browser smoke tests. Requires Playwright and a Chromium browser."""

import argparse
from pathlib import Path

from playwright.sync_api import sync_playwright


def inspect(browser, examples, screenshot=None):
    context = browser.new_context(offline=True)
    page = context.new_page()
    errors = []
    page.on("pageerror", lambda e: errors.append(str(e)))
    page.on(
        "request",
        lambda r: (
            errors.append(r.url) if r.url.startswith(("http:", "https:")) else None
        ),
    )
    for sample, frames, links in [
        ("Column", 3, 2),
        ("WetCycle", 7, 3),
        ("SeepageReset", 9, 3),
    ]:
        job = examples / sample
        url = (job / "index.html").as_uri()
        page.goto(url)
        for width in (375, 1280):
            page.set_viewport_size({"width": width, "height": 920})
            if (
                page.locator("tbody tr").count() != frames
                or page.locator("nav a").count() != links
            ):
                raise ValueError(sample)
            if page.evaluate("document.documentElement.scrollWidth > innerWidth"):
                raise ValueError("unexpected horizontal overflow")
            for href in page.locator("a").evaluate_all(
                "items=>items.map(item=>item.getAttribute('href'))"
            ):
                if not (job / href).is_file():
                    raise ValueError(href)
            if sample == "WetCycle" and width == 1280 and screenshot:
                page.screenshot(path=str(screenshot))
        for i in range(links):
            card = page.locator("nav a").nth(i)
            destination = card.get_attribute("href")
            card.click()
            page.wait_for_url((job / destination).as_uri())
            page.wait_for_load_state()
            page.go_back()
            page.wait_for_url(url)
        print(sample, frames, "rows", links, "pages")
    context.close()
    if errors:
        raise ValueError(errors)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("examples", type=Path)
    parser.add_argument("browser", type=Path)
    parser.add_argument("--screenshot", type=Path)
    a = parser.parse_args()
    with sync_playwright() as playwright:
        browser = playwright.chromium.launch(
            executable_path=str(a.browser), headless=True
        )
        try:
            inspect(browser, a.examples.resolve(), a.screenshot)
        finally:
            browser.close()
