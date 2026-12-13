"""Exercise the actual diagnostics from a WetRefined result or its checkpoint offline."""

import argparse
import math
from pathlib import Path

from playwright.sync_api import sync_playwright


def verify(tab, html, width, midpoint=False, weighted=False):
    errors = []
    tab.on("pageerror", lambda e: errors.append(str(e)))
    tab.set_viewport_size({"width": width, "height": 915})
    tab.goto(html.as_uri())
    assert tab.locator("#phase option").count() == 7
    assert tab.locator("#metric option").count() == 8
    full = tab.evaluate("data.status==='complete'")
    assert full or tab.evaluate("data.status==='checkpoint' && data.stoppedPhase===3")
    assert not (midpoint or weighted) or full
    accepted = 481 if weighted else 3100 if midpoint else 482 if full else 178
    assert tab.evaluate("data.accepted") == accepted
    assert tab.evaluate("data.rejected") == (468 if midpoint else 508 if full else 162)
    expected = [8, 8, 8, 12, 8, 16, 8] if midpoint else [4, 4, 4, 8, 4, 8, 4]
    for i, floor in enumerate(expected):
        tab.locator("#phase").select_option(str(i))
        tab.locator("#metric").select_option("width")
        label = "2.3842e-7" if i == 2 else "9.5367e-7"
        if midpoint:
            label = "1.4901e-8" if i == 2 else "5.9605e-8"
        note = tab.locator("#phaseNote").inner_text()
        assert ("全点接触後の増分提案" in note) == (weighted and i == 3)
        if weighted and i == 3:
            assert "次の増分案" not in tab.locator("#detail").inner_text()
            tab.evaluate(
                "select(phase.trials.findIndex(r => r.tag === 'ok' && r.target === 0.9375))"
            )
            assert tab.evaluate("current().path.proposal") == 0.0125
            assert tab.evaluate("phase.trials[index + 1].target") == 0.95
            assert "次の増分案" in tab.locator("#detail").inner_text()
            assert tab.evaluate("current().path.slip < 0.03")
            tab.locator("#next").click()
            assert tab.evaluate("current().target") == 0.95
        assert "接触分割下限 " + str(floor) in note and "最小増分 " + label in note, (
            note
        )
        populated = full or i <= 3
        if populated:
            assert "最小増分設定 " + label in tab.locator("#scale").inner_text()
        for metric, title in (("slip", "滑り"), ("dissipation", "散逸")):
            tab.locator("#metric").select_option(metric)
            assert tab.locator("#plotTitle").inner_text() == title + "誤差 / 許容値"
            scale = tab.locator("#scale").inner_text()
            assert ("誤差比の上限 1" in scale) == populated, scale
            model = tab.evaluate("""() => ({
                ratios: phase.trials.map(row=>row.path[metric()]),
                points: marks.map(point=>point[1]),height:canvas.clientHeight
            })""")
            ratios = model["ratios"]
            assert len(ratios) == len(model["points"])
            peak = max(ratios, default=0)
            assert ("1超は対数" in scale) == (peak > 1)
            high = 1 + math.ceil(math.log10(peak)) if peak > 1 else 1
            bottom = model["height"] - 36
            for x, y in zip(ratios, model["points"], strict=True):
                u = 1 + math.log10(x) if x > 1 else x
                assert abs(y - (bottom - (bottom - 21) * u / high)) < 1e-8
            assert not tab.evaluate("document.documentElement.scrollWidth>innerWidth")
    assert not errors, errors
    print("Verified", html.name, "at", width, "px")


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("browser", type=Path)
    cli.add_argument("html", nargs="+", type=Path)
    variant = cli.add_mutually_exclusive_group()
    variant.add_argument(
        "--midpoint", action="store_true", help="check the 80% opening N256 case"
    )
    variant.add_argument(
        "--weighted", action="store_true", help="check the weighted WetRefined case"
    )
    a = cli.parse_args()
    if not __debug__:
        raise RuntimeError("requires Python assertions")
    with sync_playwright() as pw:
        browser = pw.chromium.launch(executable_path=a.browser, headless=True)
        for name in a.html:
            for width in (1280, 375):
                t = browser.new_page(offline=True)
                verify(t, name.resolve(), width, a.midpoint, a.weighted)
                t.close()
        browser.close()
