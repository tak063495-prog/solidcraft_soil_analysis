"""Exercise saved stress diagrams and compare downloaded values offline."""

import argparse
import csv
import math
from pathlib import Path

from playwright.sync_api import sync_playwright


def require(ok, message):
    if not ok:
        raise ValueError(message)


def load(path):
    with path.open(encoding="utf8", newline="") as stream:
        header, *rows = csv.reader(stream)
    return header, rows


def check(page, folder, out):
    header, rows = load(folder / "stress.csv")
    page.goto((folder / "index.html").as_uri())
    m = len({r[0] for r in rows})
    n = len(rows) // m
    require(page.locator("#history tr").count() == m, "history table")
    for width in [1280, 375]:
        page.set_viewport_size({"width": width, "height": 910})
        require(
            not page.evaluate("document.documentElement.scrollWidth>innerWidth"),
            "width",
        )
        if out and folder.name in ("SeepageReset", "layer", "excavation"):
            page.screenshot(
                path=str(out / f"{folder.name}-{width}.png"), full_page=True
            )
        page.locator("#history button").first.click()
        require(page.input_value("#stage") == "0", "select from table")
        page.select_option("#stage", str(m - 1))
        page.locator("#total").uncheck()
        page.locator("#cloud").uncheck()
        require(page.evaluate("targets.length") <= m, "hidden total and cloud")
        page.locator("#total").check()
        page.locator("#cloud").check()
        first = page.evaluate("targets.at(-1)")
        if first:
            page.locator("#plot").click(position={"x": first[0], "y": first[1]})
            require(int(page.input_value("#stage")) == first[3], "select marker")
        page.select_option("#stage", str(m - 1))
        if page.is_enabled("#peak"):
            page.click("#peak")
    cases = page.evaluate("""()=>{
      const cases=[];
      for(const opt of region.options){
        region.value=opt.value;region.dispatchEvent(new Event("change"));
        for(let i=0;i<frames.length;i++){
          stage.value=i;stage.dispatchEvent(new Event("change"));
          $("peak").click();
          cases.push([i,region.value,$("point").value,$("count").textContent,$("peak").disabled,
            Array.from($("metrics").querySelectorAll("strong"),e=>e.textContent),Array.from($("history").rows[i].cells,c=>c.textContent)]);
        }
      }
      return cases;
    }""")
    for i, reg, pid, count, disabled, metrics, display in cases:
        stage = rows[n * i : n * (i + 1)]
        candidates = [r for r in stage if r[9] == "1" and (reg == "" or r[4] == reg)]
        require(
            count == f"有効 {len(candidates)} 点" and disabled == (not candidates),
            "active count",
        )
        if not candidates:
            require(metrics == ["—"] * 6 and display[1] == "無効", "inactive data")
            continue
        peak = max(candidates, key=lambda r: float(r[12]))
        require(pid == peak[1], "peak ID")
        for text, k in zip(
            metrics + display[1:],
            [11, 12, 13, 14, 18, 19, 10, 11, 12, 13, 14, 18, 19, 15, 16, 17, 20],
            strict=True,
        ):
            require(
                math.isclose(
                    float(text), float(peak[k]), rel_tol=5.1e-6, abs_tol=1e-15
                ),
                "displayed value",
            )
    page.select_option("#region", "")
    page.select_option("#stage", "0")
    page.fill("#point", rows[-1][1])
    page.locator("#point").press("Enter")
    require(page.inner_text("#selected") == "点 " + rows[-1][1], "ID lookup")
    target = next(r for r in rows[:n] if r[9] == "1")
    for axis, value in zip("xyz", target[5:8], strict=True):
        page.fill("#" + axis, value)
    page.click("#nearest")
    require(page.input_value("#point") == target[1], "nearest point")
    if folder.name == "excavation":
        gone = next(r for r in rows[-n:] if r[9] == "0")
        page.fill("#point", gone[1])
        page.click("#go")
        page.select_option("#stage", str(m - 1))
        require(page.inner_text("#active").endswith("無効"), "excavation")
    with page.expect_download() as result:
        page.click("#save")
    browser_header, download = load(result.value.path())
    require(header == browser_header, "columns")
    for a, b in zip(rows, download, strict=True):
        for x, y in zip(a, b, strict=True):
            require(x == y or float(x) == float(y), "download")
    return len(cases), len(rows)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("root", type=Path)
    parser.add_argument("--browser", required=True, type=Path)
    parser.add_argument("--screens", type=Path)
    a = parser.parse_args()
    if a.screens:
        a.screens.mkdir(parents=True, exist_ok=True)
    with sync_playwright() as p:
        browser = p.chromium.launch(executable_path=str(a.browser), headless=True)
        page = browser.new_page(offline=True)
        errors = []
        page.on("pageerror", lambda e: errors.append(str(e)))
        page.on(
            "request",
            lambda e: (
                errors.append(e.url) if e.url.startswith(("http:", "https:")) else None
            ),
        )
        total = lines = 0
        for key in (
            "SeepageReset",
            "excavation",
            "layer",
            "Column",
            "wet",
            "dry",
            "WetCycle",
        ):
            counts, records = check(page, a.root.resolve() / key, a.screens)
            require(not errors, errors)
            total += counts
            lines += records
            print(key, counts, records, flush=True)
        browser.close()
        print(total, lines, flush=True)
