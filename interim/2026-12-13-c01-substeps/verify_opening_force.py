"""Check both views, all interval and point values and the downloaded CSV offline."""

import argparse
import csv
from pathlib import Path

from opening_force_view import HERE, read, render
from playwright.sync_api import sync_playwright


def verify(page, path, width, shots):
    data = read(path.with_suffix(".json"))
    assert render(data) == path.read_bytes()
    errors = []
    page.on("pageerror", lambda e: errors.append(str(e)))
    page.goto(path.resolve().as_uri())
    rows = data["before_separation"]
    points = data["points"]
    mode = page.locator("#mode")
    assert page.locator(".mark").count() == 32
    assert page.locator(".bar").count() == len(rows)
    assert not errors, errors
    for key in ("generated", "observed"):
        mode.select_option(key)
        page.locator("#worst").click()
        idx = min(range(len(rows)), key=lambda j: sum(rows[j][key + "_by_level"]))
        assert page.locator("#sample").input_value() == str(idx + 1)
        assert int(page.locator("#point").input_value()) == max(
            range(32), key=lambda q: abs(points[q][key][idx])
        )
        if shots:
            page.screenshot(path=shots / f"force-{key}-{width}.png", full_page=True)
        for j, row in enumerate(rows):
            page.locator(".bar").nth(j).click()
            total = float(page.locator("#sum").text_content().split()[0])
            assert abs(total - sum(row[key + "_by_level"])) < 5.1e-6
            assert page.locator("#sample").input_value() == str(j + 1)
            assert not page.evaluate("document.documentElement.scrollWidth>innerWidth")
            cells = page.locator("#levels tr").all_text_contents()
            assert len(cells) == 3
            for q, text in enumerate(
                page.locator(".mark").evaluate_all(
                    "marks=>marks.map(m=>m.getAttribute('aria-label'))"
                )
            ):
                assert text.split()[:2] == ["積分点", str(q)]
                assert abs(float(text.split()[2]) - points[q][key][j]) < 5.1e-6
        page.locator("#sample").press("Home")
        assert page.locator(".bar").first.get_attribute("aria-pressed") == "true"
        page.locator("#point").select_option("3")
        assert "積分点 3　" in page.locator("#detail").text_content()
        page.locator(".mark").nth(21).press("Enter")
        assert page.locator("#point").input_value() == "21"
    with page.expect_download() as event:
        page.locator("#export").click()
    file = event.value
    assert file.suggested_filename == "opening-force-" + data["variant"] + ".csv"
    with file.path().open(newline="", encoding="utf-8") as stream:
        table = list(csv.reader(stream))
    assert len(table) == 1 + len(rows) * 32
    for i, line in enumerate(table[1:]):
        j, q = divmod(i, 32)
        p = points[q]
        counts = rows[j]["accepted"]
        assert line[0] == data["variant"]
        assert list(map(float, line[1:])) == [
            j + 1,
            q,
            *p["position_m"][:2],
            int(j + 1 < p["first_open_sample"]),
            p["observed"][j],
            p["generated"][j],
            *counts["original"],
            *counts[data["variant"]],
        ]
    assert not errors, errors
    print(width, len(table) - 1, "CSV rows verified", flush=True)


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("edge", type=Path)
    cli.add_argument("--page", type=Path, default=HERE / "opening-force.html")
    cli.add_argument("--shots", type=Path)
    args = cli.parse_args()
    if not __debug__:
        raise RuntimeError("assertions required")
    with sync_playwright() as driver:
        browser = driver.chromium.launch(executable_path=args.edge, headless=True)
        for width in (1280, 375):
            page = browser.new_page(
                offline=True, viewport={"width": width, "height": 980}
            )
            verify(page, args.page, width, args.shots)
            page.close()
        browser.close()
