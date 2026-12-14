"""Check the full-width offline display and every displacement-gap CSV row."""

import argparse
import base64
import csv
import math
from itertools import combinations
from pathlib import Path

import numpy as np
from full_view import PAGE, build, render
from playwright.sync_api import sync_playwright


def array(field):
    return np.frombuffer(
        base64.b64decode(field["data"], validate=True), dtype="<f8"
    ).reshape(-1, 3321, 2)


def scores(frame, kind):
    u = array(frame["field"])
    if kind == "half":
        half = array(frame["half"])[[0, 1, 2, 1, 0]]
        pairs = [(i, i) for i in range(5)]
        diff = u - half
    else:
        if kind == "mirror":
            pairs = [(0, 4), (1, 3)]
        else:
            pairs = list(combinations(range(0, 5, 2 if kind == "three" else 1), 2))
        diff = np.array([u[a] - u[b] for a, b in pairs])
    return pairs, np.linalg.norm(diff, axis=2) * 1e6


def inspect_csv(page, data, frame, kind, ids, pairs, values):
    with page.expect_download() as d:
        page.click("#csv")
    with d.value.path().open(encoding="ascii", newline="") as f:
        reader = csv.DictReader(f)
        for row, i in zip(reader, ids, strict=True):
            assert int(row["position"]) == i + 1 and row["comparison"] == kind
            assert float(row["gravity_fraction"]) == frame["gravity"]
            assert int(row["reference_node"] or "0") == data["reference"][i]
            assert [float(row[k]) for k in ("x_m", "z_m")] == data["xz"][i]
            assert row["audit_sha256"] == frame["audit"]
            a, b = [float(row[k]) * 4 for k in ("depth_a_m", "depth_b_m")]
            v = float(row["max_difference_um"])
            assert math.isclose(v, values[pairs.index((a, b)), i], rel_tol=1e-12)
            assert math.isclose(v, max(values[:, i]), rel_tol=1e-12)


def inspect(page, data, width):
    page.goto(PAGE.resolve().as_uri())
    page.wait_for_selector("#value:not(:empty)")
    refs = [i for i, n in enumerate(data["reference"]) if n]
    for j, frame in enumerate(data["frames"]):
        page.select_option("#stage", str(j))
        assert page.locator("#source").text_content() == frame["audit"]
        assert page.locator("#boundHash").text_content() == frame["bound_audit"]
        peak = frame["peak"]
        assert (
            page.inner_text("#boundedGap")
            == f"{peak['rounded_mesh_ceil_pm'] / 1e6:.6f} µm"
        )
        assert page.inner_text("#yielded") == f"{100 * frame['plastic']:.3f}%"
        if peak["witness"]:
            assert f"区画 {peak['witness']['prism']} " in page.inner_text("#detail")
        page.click("#comparePeak")
        assert (
            page.input_value("#metric") == "five"
            and page.input_value("#range") == "all"
        )
        assert page.inner_text("#value") == page.inner_text("#measuredGap")
        assert page.locator("#metric option[value=half]").is_disabled() == (
            frame["half"] is None
        )
        if not frame["metrics"]:
            assert "未判定" in page.inner_text("#result")
        for kind in ("three", "five", "mirror", "half"):
            if kind == "half" and not frame["half"]:
                continue
            pairs, values = scores(frame, kind)
            page.select_option("#metric", kind)
            for name, ids in [("ref", refs), ("all", list(range(3321)))]:
                page.select_option("#range", name)
                page.click("#peak")
                site = int(page.input_value("#pick")) - 1
                assert site in ids and math.isclose(
                    values[:, ids].max(), values[:, site].max(), rel_tol=1e-12
                )
                assert page.inner_text("#value") == page.inner_text("#top")
                assert page.locator("#table tr").count() == 5
                assert page.locator("#table .emph").count() == (
                    1 if kind == "half" else 2
                )
                assert page.evaluate("document.documentElement.scrollWidth<=innerWidth")
                if width == 1280:
                    inspect_csv(page, data, frame, kind, ids, pairs, values)
    page.select_option("#stage", "0")
    page.select_option("#metric", "three")
    page.select_option("#range", "ref")
    page.click("#peak")
    assert page.inner_text("#point") == "参照節点 659"
    assert page.inner_text("#value") == "0.334393 µm"
    page.locator("#map").click()
    assert page.inner_text("#point") != "参照節点 659"
    extra = data["reference"].index(0) + 1
    page.fill("#pick", str(extra))
    page.press("#pick", "Tab")
    assert page.input_value("#range") == "all"
    assert "参照外" in page.inner_text("#point")
    page.click("#next")
    page.click("#prev")
    assert int(page.input_value("#pick")) == extra
    print(width, "px", len(data["frames"]), "states OK", flush=True)


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("edge", type=Path)
    cli.add_argument("--through", required=True, type=int)
    cli.add_argument("--terminal", action="store_true")
    args = cli.parse_args()
    data = build(args.through, args.terminal)
    if not __debug__ or render(data) != PAGE.read_bytes():
        raise ValueError("page differs or assertions disabled")
    errors = []
    with sync_playwright() as pw:
        browser = pw.chromium.launch(executable_path=args.edge, headless=True)
        for width in (1280, 375, 320):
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
            page.set_default_timeout(5000)
            inspect(page, data, width)
            page.close()
        browser.close()
    assert not errors, errors
