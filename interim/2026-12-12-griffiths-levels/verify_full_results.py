"""Open the published-in-place summary and the extracted offline copy in Edge."""

import argparse
import hashlib
import tempfile
import zipfile
from pathlib import Path

from full_results import ERRORS, FULL, HALF, HISTORY, PAGE, PREFIX, indicators
from playwright.sync_api import sync_playwright
from secant_path import read


def inspect(page, path, width):
    page.goto(path.resolve().as_uri())
    audit = read(FULL)
    scores = audit["full_displacement_metrics"]
    assert page.locator("svg title").count() == 661
    assert page.locator("svg circle").count() == 662
    peak = audit["reference_three"]
    assert f"節点 {peak['reference_node']}" in page.inner_text("figcaption")
    assert f"{peak['gap_mm'] * 1000:.6f} µm" in page.inner_text("figcaption")
    assert (
        page.locator("details code").text_content()
        == hashlib.sha256(FULL.read_bytes()).hexdigest()
    )
    assert page.locator("tbody tr").count() == 3
    reference = read(HALF)["reflected_diagnostic_only"]
    one = read(FULL.parent.parent / "2026-12-13-slope-linear/full-gravity/level.json")
    count = 0
    for j, limit in enumerate((0.05, 0.10, 0.01)):
        row = page.locator("tbody tr").nth(j).locator("td")
        for k, case in enumerate((one, reference, scores)):
            assert row.nth(k + 1).inner_text() == f"{100 * indicators(case)[j]:.4f}%"
        passed = indicators(scores)[j] <= limit
        count += int(passed)
        assert row.nth(5).inner_text() == ("目標内" if passed else "未達")
    assert f"{count} / 3" in page.inner_text("#count")
    assert page.evaluate("document.documentElement.scrollWidth<=innerWidth")
    assert page.locator("nav a").count() == 2
    page.click(f'nav a[href="{HISTORY.name}"]')
    page.wait_for_selector("#value:not(:empty)")
    assert "保持後" in page.locator("#stage option:checked").inner_text()
    assert "全重力と保持を確認" in page.inner_text("#result")
    assert page.locator("#material").is_visible()
    page.go_back()
    page.click(f'nav a[href="{ERRORS.name}"]')
    page.wait_for_selector("#delta:not(:empty)")
    assert page.input_value("#pair") == "one-full"
    assert page.locator("#pair option").count() == 3
    print(path.name, width, "px", count, "targets, both offline links OK", flush=True)


def extract_pages(path, root):
    with zipfile.ZipFile(path) as z:
        # Open only the three expected pages and compare all others to the manifest.
        manifest = z.read(PREFIX + "SHA256.txt").decode("ascii").splitlines()
        assert len(manifest) == len(z.namelist()) - 1
        for line in manifest:
            expected, name = line.split("  ")
            assert hashlib.sha256(z.read(PREFIX + name)).hexdigest() == expected
        for name, source in (
            ("index.html", PAGE),
            (HISTORY.name, HISTORY),
            (ERRORS.name, ERRORS),
        ):
            raw = z.read(PREFIX + name)
            assert raw == source.read_bytes()
            (root / name).write_bytes(raw)
    return root / "index.html"


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("edge", type=Path)
    cli.add_argument("archive", type=Path)
    args = cli.parse_args()
    if not __debug__:
        raise ValueError("assertions required")
    errors = []
    with tempfile.TemporaryDirectory() as temp, sync_playwright() as pw:
        copy = extract_pages(args.archive, Path(temp))
        browser = pw.chromium.launch(executable_path=args.edge, headless=True)
        for path, width in [(PAGE, 1280), (copy, 1280), (copy, 375), (copy, 320)]:
            page = browser.new_page(
                offline=True, viewport={"width": width, "height": 900}
            )
            page.on("pageerror", lambda e: errors.append(str(e)))
            page.on(
                "request",
                lambda r: (
                    errors.append(r.url)
                    if r.url.startswith(("http:", "https:"))
                    else None
                ),
            )
            page.set_default_timeout(7000)
            inspect(page, path, width)
            page.close()
        browser.close()
    assert not errors, errors
