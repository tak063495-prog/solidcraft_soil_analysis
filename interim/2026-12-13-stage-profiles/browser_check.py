"""Optional offline Edge/Chromium check against the exported profile table."""

import argparse
import csv
import math
from pathlib import Path

from playwright.sync_api import sync_playwright


def require(ok, why):
    if not ok:
        raise ValueError(why)


def table(path):
    with path.open(encoding="utf8", newline="") as f:
        fields, *rows = csv.reader(f)
    return fields, rows


def compare(a, b):
    require(a[0] == b[0], "wrong field names")
    for left, right in zip(a[1], b[1], strict=True):
        for x, y in zip(left, right, strict=True):
            require(x == y or float(x) == float(y), "downloaded value")


def inspect(browser, folder, screens):
    context = browser.new_context(offline=True)
    errors = []
    page = context.new_page()
    page.on("pageerror", lambda e: errors.append(str(e)))
    page.on(
        "request",
        lambda r: (
            errors.append(r.url) if r.url.startswith(("http:", "https:")) else None
        ),
    )
    checks = 0
    for name in ("lower", "upper", "bottom", "top", "wet", "seep", "diagonal"):
        job = folder / name
        original = table(job / "profile.csv")
        n = int(original[1][-1][1]) + 1
        m = int(original[1][-1][0]) + 1
        page.goto((job / "index.html").as_uri())
        for width in [1280, 375]:
            page.set_viewport_size({"width": width, "height": 920})
            require(
                not page.evaluate("document.documentElement.scrollWidth>innerWidth"),
                "overflow",
            )
            require(page.locator("#history tr").count() == m, "history")
            if name in ("lower", "top", "upper", "seep") and screens:
                page.screenshot(
                    path=str(screens / f"{name}-{width}.png"), full_page=True
                )
            page.locator("#pick").press("Home")
            page.locator("#next").click()
            require(page.input_value("#pick") == "1", "next")
            page.locator("#prev").click()
            require(page.input_value("#pick") == "0", "previous")
            page.locator("#plot").click(
                position={
                    "x": max(2, page.locator("#plot").bounding_box()["width"] - 24),
                    "y": 40,
                }
            )
            require(int(page.input_value("#pick")) >= n - 2, "plot click")
            page.locator("#history button").first.click()
            require(page.input_value("#frame") == "0", "select from history")
            page.select_option("#frame", str(m - 1))
            samples = original[1][-n:]
            available = [
                (j, -float(r[11])) for j, r in enumerate(samples) if r[6] == "active"
            ]
            require(
                page.locator("#extremes").is_visible() == bool(available),
                "extrema visibility",
            )
            if available:
                for button, operation in [("#low", min), ("#high", max)]:
                    page.click(button)
                    first = operation(available, key=lambda row: row[1])
                    require(
                        int(page.input_value("#pick")) == first[0], "extremum station"
                    )
            page.locator("#pick").press("Home")
            page.evaluate(
                "() => { $('pick').value = Math.floor(last/2); $('pick').dispatchEvent(new Event('input')); }"
            )
        page.select_option("#compare", "-1")
        require(page.locator("#ghost").is_hidden(), "comparison off")
        page.select_option("#compare", "0")
        actual = page.evaluate("""() => {
         const values=[];
         for(let i=0;i<frames.length;i++)for(const k of [3,6,9])for(const c of ["s","x","y","z","n"]){
          $("frame").value=i;$("basis").value=k;$("component").value=c;
          $("pick").value=Math.floor(last/2);render();
          values.push([i,k,c,$("amount").textContent,plot.querySelectorAll("circle").length,plot.querySelectorAll("rect").length,$("delta").textContent]);
         }
         return values;
        }""")

        def val(row, k, c):
            if row[6] != "active":
                return None
            x, y, z = map(float, row[k + 6 : k + 9])
            return {"x": x, "y": y, "z": z, "n": math.hypot(x, y, z), "s": -z}[c]

        def count(i, original=original, n=n):
            return sum(r[6] == "active" for r in original[1][i * n : (i + 1) * n])

        for i, k, c, text, marks, ghost, delta in actual:
            row = original[1][i * n + n // 2]
            require(
                marks == count(i) and ghost == (count(0) if i else 0),
                "plotted point count",
            )
            v = val(row, k, c)
            previous = val(original[1][n // 2], k, c)
            if v is None:
                require(
                    text == {"inactive": "無効", "outside": "対象外"}[row[6]],
                    "missing datum",
                )
            else:
                require(
                    math.isclose(
                        v, float(text.split()[0]), rel_tol=5.1e-6, abs_tol=1e-15
                    ),
                    (i, k, c, v, text),
                )
                if previous is not None and i:
                    require(
                        math.isclose(
                            v - previous,
                            float(delta.split()[-2]),
                            rel_tol=5.1e-6,
                            abs_tol=1e-14,
                        ),
                        "delta",
                    )
            checks += 1
        with page.expect_download() as report:
            page.click("#download")
        compare(original, table(report.value.path()))
        print(name, m, n, checks, flush=True)
    context.close()
    require(not errors, errors)
    print("plotted cases", checks)


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("directory", type=Path)
    cli.add_argument("--browser", required=True, type=Path)
    cli.add_argument("--screens", type=Path)
    a = cli.parse_args()
    if a.screens:
        a.screens.mkdir(parents=True, exist_ok=True)
    with sync_playwright() as p:
        b = p.chromium.launch(executable_path=str(a.browser), headless=True)
        inspect(b, a.directory.resolve(), a.screens)
        b.close()
