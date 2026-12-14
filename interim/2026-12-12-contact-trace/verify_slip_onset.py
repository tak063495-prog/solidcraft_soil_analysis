"""Verify the offline C-02 shear decisions, charts and 8,312 exported observations."""

import argparse
import csv
from pathlib import Path

from playwright.sync_api import sync_playwright
from slip_onset_view import PAGE, THRESHOLD, render, series


def verify(page, rows, width, preview):
    problems = []
    page.on("pageerror", lambda e: problems.append(str(e)))
    page.on(
        "request",
        lambda req: (
            problems.append(req.url) if not req.url.startswith("file:") else None
        ),
    )
    page.goto(PAGE.resolve().as_uri())
    if preview:
        page.screenshot(path=preview / f"shear-{width}.png", full_page=True)
    for s, side in rows.items():
        page.select_option("#side", s)
        for j in (0, 1):
            page.select_option("#kind", str(j))
            old = j + 2
            new = j + 4
            wins = [
                i
                for i, r in enumerate(side, 1)
                if r[new] is not None
                and r[new] <= THRESHOLD
                and (r[old] is None or r[old] > THRESHOLD)
            ]
            start, end = wins[0], wins[-1]
            assert page.input_value("#step") == str(start)
            assert page.inner_text("#added") == f"{len(wins)} 件（{start} ～ {end}）"
            assert page.inner_text("#nowStatus") == "0.1% 以内"
            assert page.inner_text("#oldStatus") != "0.1% 以内"
            assert page.evaluate("document.documentElement.scrollWidth<=innerWidth")
            page.click("#prev")
            assert page.inner_text("#nowStatus") != "0.1% 以内"
            page.click("#next")
            page.fill("#step", "830")
            page.press("#step", "Tab")
            assert page.is_disabled("#prev")
            assert page.inner_text("#old") == "算出保留"
            assert page.inner_text("#now") == f"{side[829][new] / 1e7:.7f}%"
            page.press("#range", "End")
            assert page.is_disabled("#next")
            page.click("#curve", position={"x": 45, "y": 30})
            assert page.input_value("#step") == "830"
            page.click("#jump")
            assert page.input_value("#step") == str(start)
            assert page.evaluate("""() => {
                const c=document.querySelector('canvas');
                const v=c.getContext('2d').getImageData(0,0,c.width,c.height).data;
                let n=0;
                for(let i=0;i<v.length;i+=4) if(v[i+1]===105 && v[i+2]===91 && v[i+3]===255)n++;
                return n>40;
            }""")
    page.click("summary")
    with page.expect_download() as e:
        page.click("#csv")
    with e.value.path().open(encoding="utf-8-sig", newline="") as f:
        reader = csv.reader(f)
        assert len(next(reader)) == 8
        for s, side in rows.items():
            for i, r in enumerate(side, 1):
                line = next(reader)
                assert line[:3] == [s, str(i), str(r[0] + 1)]
                assert [int(v) if v else None for v in line[3:]] == r[1:]
        assert next(reader, None) is None
    assert not problems, problems
    print(width, "4 selections and 8312 rows passed", flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("browser", type=Path)
    parser.add_argument("--preview", type=Path)
    args = parser.parse_args()
    if not __debug__ or PAGE.read_bytes() != render():
        raise ValueError("unexpected page or disabled checks")
    rows = series()
    with sync_playwright() as p:
        browser = p.chromium.launch(executable_path=args.browser, headless=True)
        for width in (1280, 375, 320):
            page = browser.new_page(
                offline=True, viewport={"width": width, "height": 950}
            )
            verify(page, rows, width, args.preview)
            page.close()
        browser.close()
