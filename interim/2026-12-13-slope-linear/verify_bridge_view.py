"""Check offline section switching, physical fields, identification and CSV."""

import argparse
import csv
import json
from pathlib import Path

from bridge_view import PAGE, render
from playwright.sync_api import sync_playwright


def verify(page, source, width, shots):
    errors = []
    page.on("pageerror", lambda exc: errors.append(str(exc)))
    page.set_viewport_size({"width": width, "height": 925})
    page.goto(source.as_uri())
    page.wait_for_selector("#step:not(:empty)")
    data = json.loads(page.locator("#data").text_content())
    assert render(data) == source.read_bytes()
    frames = data["frames"]
    if frames[-1]["summary"]["generation"] == 4096:
        assert page.locator('a[href="../held-nodes.html"]').count() == 1
        assert (source.parent.parent / "held-nodes.html").is_file()
        assert "全重力の保持を確認" in page.inner_text("body")
    assert page.locator("#table tr").count() == len(frames)
    if shots:
        page.screenshot(path=shots / f"branch-{width}.png")
    for j, f in enumerate(frames):
        page.locator("#tabs button").nth(j).click()
        s = f["summary"]
        assert f"{s['generation']:,} / 4,096" in page.inner_text("#step")
        assert ("元の停止位置" if j == 0 else "確認済みの保存位置") in page.inner_text(
            "#step"
        )
        assert not page.evaluate("document.documentElement.scrollWidth>innerWidth")
        for k in range(4):
            page.select_option("#field", str(k))
            page.click("#peak")
            cell = int(page.input_value("#cell"))
            value = max(row[k] for row in f["fields"])
            assert f["fields"][cell][k] == value
            assert abs(
                float(page.inner_text("#value").split()[0]) - value
            ) <= 1e-6 * abs(value)
    page.check("#edges")
    page.check("#vectors")
    page.uncheck("#lock")
    page.fill("#cell", "10")
    page.locator("#cell").press("Enter")
    page.locator("#history button").first.click()
    assert page.input_value("#cell") == "10"
    assert page.locator("#tabs button").first.get_attribute("aria-pressed") == "true"
    with page.expect_download() as download:
        page.click("#csv")
    doc = download.value
    assert doc.suggested_filename == "Griffiths_checkpoints.csv"
    with doc.path().open(encoding="ascii", newline="") as stream:
        rows = list(csv.reader(stream))
    for f, values in zip(frames, rows[1:], strict=True):
        s = f["summary"]
        assert [float(x) for x in values[:-1]] == [
            s["generation"],
            s["progress"],
            s["accepted"],
            s["rejected"],
            s["residual"],
            s["displacement"]["norm_mm"],
            s["peak"]["value"],
            s["strain_max"],
            s["assembled_ratio"],
            s["assembled_peak"],
        ]
        assert values[-1] == s["sha256"]
    assert not errors, errors
    print(width, len(frames), "sections verified", flush=True)


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("browser", type=Path)
    cli.add_argument("--source", type=lambda s: Path(s).resolve(), default=PAGE)
    cli.add_argument("--shots", type=Path)
    args = cli.parse_args()
    if not __debug__:
        raise RuntimeError("assertions required")
    with sync_playwright() as p:
        browser = p.chromium.launch(executable_path=args.browser, headless=True)
        for width in (1280, 820, 375, 320):
            page = browser.new_page(offline=True)
            verify(page, args.source, width, args.shots)
            page.close()
        browser.close()
