"""Offline browser checks for matched loads and all 4,305 exported nodal pairs."""

import argparse
import csv
from itertools import combinations
from pathlib import Path

import numpy as np
from five_depth import PAGE, embedded, unpack
from playwright.sync_api import sync_playwright


def check_csv(file, data, frames):
    with file.open(encoding="utf8", newline="") as f:
        rows = list(csv.DictReader(f))
    assert len(rows) == 4305

    def column(name):
        return np.array([float(r[name]) for r in rows])

    np.testing.assert_array_equal(
        column("site_1based"), np.repeat(np.arange(1, 862), 5)
    )
    np.testing.assert_array_equal(
        [int(r["reference_node"] or 0) for r in rows],
        np.repeat([i or 0 for i in data["reference"]], 5),
    )
    np.testing.assert_array_equal(
        column("node_0based"), np.asarray(data["ids"]).T.ravel()
    )
    for axis, label in enumerate(("x_m", "z_m")):
        np.testing.assert_array_equal(
            column(label), np.repeat(np.asarray(data["xz"])[:, axis], 5)
        )
    np.testing.assert_array_equal(column("depth_m"), np.tile(data["depths"], 861))
    np.testing.assert_array_equal(
        column("gravity_fraction"), np.full(len(rows), frames[0]["progress"])
    )
    field = [unpack(frame) * 1000 for frame in frames]
    for label, u in zip(("straight", "mirror"), field, strict=True):
        for axis, name in enumerate(("x", "z")):
            np.testing.assert_allclose(
                column(label + "_" + name + "_mm"),
                u[:, :, axis].T.ravel(),
                rtol=1e-13,
                atol=1e-15,
            )
        maximum = np.max(
            [np.linalg.norm(u[b] - u[a], axis=1) for a, b in combinations(range(5), 2)],
            axis=0,
        )
        np.testing.assert_allclose(
            column(label + "_gap_5_mm"), np.repeat(maximum, 5), rtol=1e-10, atol=1e-13
        )
    np.testing.assert_allclose(
        column("change_mm"),
        np.linalg.norm(field[1] - field[0], axis=2).T.ravel(),
        atol=1e-13,
        rtol=1e-10,
    )


def inspect(page, path, data, width):
    errors = []
    page.on("pageerror", lambda err: errors.append(str(err)))
    page.on(
        "request",
        lambda request: (
            errors.append(request.url) if not request.url.startswith("file:") else None
        ),
    )
    page.goto(path.as_uri())
    assert page.locator("#step option").count() == len(data["pairs"])
    assert page.locator("#step").input_value() == str(len(data["pairs"]) - 1)
    for index, pair in enumerate(data["pairs"]):
        page.select_option("#step", str(index))
        frames = [
            c["frames"][i] for c, i in zip(data["cases"], pair["indices"], strict=True)
        ]
        assert ("全重力・保持確認済み" in page.inner_text("#status")) == (
            pair["progress"] == 1
        )
        assert ("一致" in page.inner_text("#caption")) == pair["same_history"]
        for key, count in (("five", 661), ("all", 861), ("three", 661)):
            page.select_option("#scope", key)
            assert page.locator("#pick option").count() == count
            for j, f in enumerate(frames):
                page.click(f"#jump{j}")
                assert int(page.locator("#pick").input_value()) == f[key]["site"]
                assert f"{f[key]['gap_mm'] * 1000:.4f}" in page.inner_text(f"#score{j}")
            page.click("#largest")
            site = int(page.locator("#pick").input_value())
            for axis in (0, 1):
                page.select_option("#component", str(axis))
                rows = page.locator("#values tr").evaluate_all(
                    "rows=>rows.map(r=>Array.from(r.cells,c=>Number(c.textContent)))"
                )
                a, b = [unpack(f)[:, site, axis] * 1e6 for f in frames]
                np.testing.assert_allclose(
                    rows,
                    np.column_stack((data["depths"], a, b, b - a)),
                    rtol=0,
                    atol=0.000051,
                )
            assert page.evaluate("document.documentElement.scrollWidth<=innerWidth"), (
                key,
                width,
                index,
            )
        if width == 1280 or index == len(data["pairs"]) - 1:
            with page.expect_download() as pending:
                page.click("#csv")
            check_csv(pending.value.path(), data, frames)
    page.locator("#trace button").first.click()
    assert page.locator("#step").input_value() == "0"
    page.locator("#map").click()
    assert page.locator("#values tr").count() == 5
    assert not errors, errors
    print(
        width,
        len(data["pairs"]),
        "load pairs, 3 scopes, both axes, 4305-row exports OK",
        flush=True,
    )


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("browser", type=Path)
    cli.add_argument("--html", type=Path, default=PAGE)
    args = cli.parse_args()
    if not __debug__:
        raise ValueError("assertions required")
    path = args.html.resolve(strict=True)
    data = embedded(path)
    with sync_playwright() as pw:
        browser = pw.chromium.launch(executable_path=args.browser, headless=True)
        for width in (1280, 375, 320):
            page = browser.new_page(
                viewport={"width": width, "height": 920}, offline=True
            )
            inspect(page, path, data, width)
            page.close()
        browser.close()
