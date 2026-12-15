"""Exercise the offline derivative controls, matrix and CSV in Edge."""

import argparse
import math
from pathlib import Path

from tangent_view import AXES, METHODS, PAGE, catalog, render, require, spreadsheet


def check(page, data):
    page.goto(PAGE.as_uri())
    page.set_default_timeout(4000)
    for j in range(0, len(data["rows"]), len(METHODS)):
        group = data["rows"][j : j + len(METHODS)]
        for k in ("trial", "count", "basis"):
            page.select_option("#" + k, str(group[0][k]))
        verdicts = page.locator("#methods tr td:last-child").all_text_contents()
        require(
            verdicts == ["合格" if r["passed"] else "未達" for r in group],
            "wrong verdicts",
        )
        for i, r in enumerate(group):
            page.locator("#methods button").nth(i).click()
            matrix = page.locator("#matrix button")
            info = matrix.evaluate_all(
                "(els)=>els.map(el=>[el.title,el.className,el.getAttribute('aria-pressed')])"
            )
            require(len(info) == 36, "missing coefficients")
            for index, (title, css, pressed) in enumerate(info):
                err = r["errors"][index]
                prefix = f"ひずみ {AXES[index // 6]}　応力 {AXES[index % 6]}　"
                require(
                    title.startswith(prefix)
                    and math.isclose(
                        float(title.removeprefix(prefix).removesuffix(" 倍")),
                        err * 1e6,
                        rel_tol=5.01e-6,
                    )
                    and (css == "hot") == (err >= 1e-6)
                    and (pressed == "true") == (index == r["errors"].index(r["max"])),
                    "wrong heat map value",
                )
            k = (j + i) % 36
            matrix.nth(k).click()
            for id, key in (("v", "analytic"), ("d", "estimate"), ("error", "errors")):
                require(
                    math.isclose(
                        float(page.inner_text("#" + id)), r[key][k], rel_tol=5.01e-13
                    ),
                    "wrong readout",
                )
    page.click("summary")
    require(
        page.evaluate("document.documentElement.scrollWidth<=innerWidth"),
        "horizontal overflow",
    )
    with page.expect_download() as saved:
        page.click("#csv")
    require(saved.value.path().read_bytes() == spreadsheet(data), "wrong download")


def verify(binary):
    from playwright.sync_api import sync_playwright

    data = catalog()
    require(PAGE.read_bytes() == render(data), "changed page")
    with sync_playwright() as driver:
        browser = driver.chromium.launch(executable_path=binary, headless=True)
        for w in (1280, 375, 320):
            page = browser.new_page(offline=True, viewport={"width": w, "height": 880})
            problems = []
            page.on("pageerror", lambda e, problems=problems: problems.append(str(e)))
            page.on(
                "request",
                lambda r, problems=problems: (
                    problems.append(r.url)
                    if r.url.startswith(("http:", "https:"))
                    else None
                ),
            )
            check(page, data)
            require(not problems, str(problems))
            page.close()
            print(w, "48 decisions and 1728 values OK", flush=True)
        browser.close()


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--browser", type=Path, required=True)
    verify(parser.parse_args().browser)
