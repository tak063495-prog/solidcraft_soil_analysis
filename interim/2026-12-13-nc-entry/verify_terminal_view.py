"""Exercise the NC-01 maps, two series, point controls and full offline export."""

import argparse
import csv
import math
from pathlib import Path

from terminal_points import LIMIT, require, validated
from terminal_view import PAGE, render

COLS = [
    "trial",
    "series",
    "width_m",
    "point",
    "active_element",
    "local_point",
    "base_substeps",
    "selected_factor",
    "base_stopped",
    "base_stress_pct",
    "base_pc_pct",
    "base_tangent_pct",
    "stop_only_stress_pct",
    "stop_only_pc_pct",
    "stop_only_tangent_pct",
    "selected_stress_pct",
    "selected_pc_pct",
    "selected_tangent_pct",
]


def check_export(path, data):
    with path.open(encoding="utf8", newline="") as f:
        reader = csv.reader(f)
        require(next(reader) == COLS, "wrong CSV header")
        count = 0
        for group in data:
            for i, (n, factor, old, new) in enumerate(group["points"]):
                row = next(reader)
                require(
                    len(row) == len(COLS)
                    and int(row[0]) == group["trial"]
                    and row[1] == group["series"]
                    and float(row[2]) == group["width"]
                    and list(map(int, row[3:8])) == [i, i // 27, i % 27, n, factor]
                    and row[8] == str(old is None).lower(),
                    "wrong point or width",
                )
                for j, v in enumerate((old, old if old is not None else new, new)):
                    part = row[9 + j * 3 : 12 + j * 3]
                    expected = [x * 100 for x in v] if v is not None else [None] * 3
                    require(
                        [float(x) if x else None for x in part] == expected,
                        "wrong CSV metrics",
                    )
                count += 1
        require(next(reader, None) is None, "extra CSV rows")
    return count


def check_point(tab, i, row):
    require(tab.inner_text("#title") == f"点 {i}", "wrong point")
    n, f, original, selected = row
    old = original if original is not None else selected
    counts = [
        int(x) for x in tab.locator("#values td:nth-child(2)").all_text_contents()
    ]
    require(counts == [n, n if original is not None else n * f, n * f], "wrong split")
    if original is None:
        require(
            tab.inner_text("#values tr:first-child td:last-child") == "停止",
            "missing stop",
        )
    for j, pair in enumerate(zip(old, selected, strict=True)):
        text = tab.locator("#metrics tr").nth(j).locator("td").all_text_contents()[1:]
        for raw, v in zip(text, pair, strict=True):
            require(
                math.isclose(
                    float(raw.removesuffix("%")),
                    100 * v,
                    abs_tol=5.01e-6,
                    rel_tol=0.0051,
                ),
                "wrong detail",
            )


def inspect(tab, width, data):
    failures = []
    tab.on("pageerror", lambda e: failures.append(str(e)))
    tab.on(
        "request",
        lambda req: (
            failures.append(req.url)
            if req.url.startswith(("http:", "https:"))
            else None
        ),
    )
    tab.set_default_timeout(5000)
    tab.goto(PAGE.resolve().as_uri())
    for group in data:
        points = group["points"]
        tab.select_option("#trial", str(group["trial"]))
        for field in ("max", "0", "1", "2"):
            tab.select_option("#field", field)
            counts = []
            for key, column in (("left", 2), ("right", 3)):
                vals = [r[column] or r[3] for r in points]
                vs = [max(v) if field == "max" else v[int(field)] for v in vals]
                out = [i for i, v in enumerate(vs) if v > LIMIT]
                counts.append(len(out))
                require(
                    tab.inner_text("#" + key + "Count") == f"超過 {len(out)} 点"
                    and int(tab.get_attribute("#" + key + "Jump", "data-point"))
                    == vs.index(max(vs)),
                    "wrong summary",
                )
            for mode in (0, 1, 2):
                tab.click(f"[data-mode='{mode}']")
                require(
                    f"超過 {counts[int(mode == 2)]} 点　停止 {int(mode == 0)} 点"
                    in tab.inner_text("#plotNote"),
                    "wrong map mode",
                )
        tab.click("[data-point='351']")
        check_point(tab, 351, points[351])
        tab.click("#leftJump")
        check_point(tab, 272, points[272])
        tab.click("#rightJump")
        check_point(tab, 354, points[354])
        tab.fill("#point", "1295")
        tab.press("#point", "Enter")
        check_point(tab, 1295, points[-1])
        tab.click("#next")
        i = next(i for i, r in enumerate(points) if (r[2] or r[3])[2] > LIMIT)
        check_point(tab, i, points[i])
        tab.fill("#point", "1296")
        tab.click("#go")
        require(tab.input_value("#point") == str(i), "invalid input changed selection")
        canvas = tab.locator("#matrix")
        size = canvas.bounding_box()
        canvas.click(
            position={"x": size["width"] * 10.5 / 48, "y": size["height"] * 2.5 / 27}
        )
        check_point(tab, 272, points[272])
        for key in ("ArrowRight", "ArrowDown", "ArrowUp", "ArrowLeft"):
            canvas.press(key)
        check_point(tab, 272, points[272])
        require(
            tab.evaluate("document.documentElement.scrollWidth<=innerWidth"),
            "horizontal overflow",
        )
    tab.click("summary")
    require(
        tab.evaluate("document.documentElement.scrollWidth<=innerWidth"),
        "overflow in notes",
    )
    with tab.expect_download() as ready:
        tab.click("#save")
    require(
        ready.value.suggested_filename == "NC-01-material-points.csv", "wrong download"
    )
    count = check_export(ready.value.path(), data)
    require(not failures, str(failures))
    print(width, count, "OK", flush=True)


def verify(binary):
    from playwright.sync_api import sync_playwright

    data = validated()
    require(PAGE.read_bytes() == render(data), "page differs")
    with sync_playwright() as manager:
        browser = manager.chromium.launch(executable_path=binary, headless=True)
        try:
            for w in (1280, 375, 320):
                tab = browser.new_page(
                    viewport={"width": w, "height": 850}, offline=True
                )
                inspect(tab, w, data)
                tab.close()
        finally:
            browser.close()


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--browser", type=Path)
    verify(cli.parse_args().browser)
