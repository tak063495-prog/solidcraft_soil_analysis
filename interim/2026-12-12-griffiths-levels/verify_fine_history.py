"""Check offline interaction and every exported row against the measured arrays."""

import argparse
import csv
from itertools import combinations
from pathlib import Path

import numpy as np
from fine_history import PAGE, embedded, unpack
from playwright.sync_api import sync_playwright


def csv_rows(page, selector, size):
    with page.expect_download() as done:
        page.click(selector)
    with done.value.path().open(encoding="utf-8-sig", newline="") as f:
        rows = list(csv.DictReader(f))
    assert len(rows) == size
    return rows


def close(rows, name, expected):
    np.testing.assert_allclose(
        [float(r[name] or 0) for r in rows], expected, rtol=1e-11, atol=1e-13
    )


def fields(f):
    return unpack(f, "displacement_m")[[0, 1, 2, 1, 0]] * 1000


def gaps(u, planes=range(5)):
    return np.max(
        [np.linalg.norm(u[a] - u[b], axis=1) for a, b in combinations(planes, 2)],
        axis=0,
    )


def downloads(page, data, j):
    f = data["frames"][j]
    u = fields(f)
    nodes = csv_rows(page, "#csv", 16605)
    close(nodes, "gravity_fraction", f["progress"])
    close(nodes, "site", np.repeat(np.arange(1, 3322), 5))
    close(nodes, "reference_node", np.repeat(data["reference"], 5))
    close(nodes, "depth_m", np.tile(np.arange(5) * 0.25, 3321))
    close(nodes, "reflected", np.tile([0, 0, 0, 1, 1], 3321))
    for k, axis in enumerate("xz"):
        close(nodes, axis + "_m", np.repeat(np.array(data["xz"])[:, k], 5))
        close(nodes, "u" + axis + "_mm", u[:, :, k].T.ravel())
    close(nodes, "gap3_mm", np.repeat(gaps(u, (0, 2, 4)), 5))
    close(nodes, "gap5_mm", np.repeat(gaps(u), 5))
    mat = unpack(f, "materials")
    prev = data["frames"][j - 1] if j else None
    delta = mat[:, 0] - (unpack(prev, "materials")[:, 0] if j else 0.0)
    zones = csv_rows(page, "#plastic", 1600)
    close(zones, "gravity_fraction", f["progress"])
    close(zones, "previous_fraction", prev["progress"] if j else 0)
    close(zones, "prism", np.arange(1, 1601))
    centers = np.asarray(data["xz"])[data["faces"]].mean(axis=1)
    for k, axis in enumerate("xz"):
        close(zones, "center_" + axis + "_m", centers[:, k])
    close(zones, "front_volume_m3", data["volume_m3"])
    close(zones, "increment_mean_eq", delta)
    for k, name in enumerate(
        (
            "mean_eq",
            "max_eq",
            "positive_volume_ratio",
            "mean_work_kpa",
            "positive_points",
        )
    ):
        close(zones, name, mat[:, k])


def history(page, data, site):
    frames = data["frames"]
    rows = csv_rows(page, "#series", len(frames))
    assert all(
        x["unit"] == "µm" and x["measure"] == "gap" and x["kind"] == "site"
        for x in rows
    )
    close(rows, "number", site + 1)
    close(rows, "reference_node", 102)
    close(rows, "x_m", 31)
    close(rows, "z_m", 0.5)
    close(rows, "gravity_fraction", [r["progress"] for r in frames])
    close(rows, "value", [gaps(fields(f))[site] * 1000 for f in frames])
    close(
        rows, "positive_volume_ratio", [f["stats"]["volume_fraction"] for f in frames]
    )
    close(rows, "positive_points", [f["stats"]["positive"] for f in frames])
    for key in ("reflected_force", "accepted", "rejected"):
        close(rows, key, [f[key] for f in frames])


def inspect(page, path, data, width):
    errors = []
    page.on("pageerror", lambda e: errors.append(str(e)))
    page.on(
        "request",
        lambda r: errors.append(r.url) if not r.url.startswith("file:") else None,
    )
    page.goto(path.as_uri())
    page.click("summary")
    assert page.inner_text("#origin") == data["job_id"]
    page.click("summary")
    assert page.locator("#ref option").count() == 662
    assert page.locator("#history tr").count() == len(data["frames"])
    ids = np.flatnonzero(data["reference"])
    site = data["reference"].index(102)
    for j, f in enumerate(data["frames"]):
        page.locator("#stages button").nth(j).click()
        assert page.locator("#stages button[aria-pressed=true]").count() == 1
        assert float(page.inner_text("#load")) == f["progress"] * 100
        assert ("判定保留" in page.inner_text("#status")) == (f["source"] != "final")
        u = fields(f)
        gap = gaps(u)
        a = unpack(f, "materials")
        inc = a[:, 0] - (unpack(data["frames"][j - 1], "materials")[:, 0] if j else 0.0)
        assert abs(float(page.inner_text("#mref")) - gap[ids].max() * 1000) < 0.0000051
        assert abs(float(page.inner_text("#mall")) - gap.max() * 1000) < 0.0000051
        assert (
            abs(float(page.inner_text("#mvol")) - 100 * f["stats"]["volume_fraction"])
            < 0.00051
        )
        for name, y in (
            ("eq", a[:, 0] * 100),
            ("inc", inc * 100),
            ("vol", a[:, 2] * 100),
            ("work", a[:, 3]),
            ("gap", gap * 1000),
            ("disp", np.linalg.norm(u[0], axis=1)),
        ):
            page.select_option("#mode", name)
            page.click("#max")
            i = int(page.input_value("#pick")) - 1
            assert np.isclose(y[i], y.max(), rtol=1e-11, atol=1e-12)
            assert page.evaluate("document.documentElement.scrollWidth<=innerWidth"), (
                width,
                name,
            )
            assert page.locator("#detail tbody tr").count() == (
                5 if name in ("gap", "disp") else 6
            )
        page.select_option("#scale", "here")
        for d in range(5):
            page.select_option("#depth", str(d))
            expect = np.linalg.norm(u[d], axis=1).max()
            assert abs(float(page.inner_text("#limit").split()[0]) - expect) <= 5.01e-8
        page.select_option("#depth", "0")
        page.select_option("#scale", "all")
        page.click("#refmax")
        peak = int(page.input_value("#pick")) - 1
        assert data["reference"][peak] and np.isclose(gap[peak], gap[ids].max())
        page.click("#hot")
        assert int(page.input_value("#pick")) - 1 == site
        shown = page.locator("#detail tbody tr").evaluate_all(
            "rows=>rows.map(r=>Array.from(r.cells,c=>Number(c.innerText)))"
        )
        np.testing.assert_allclose(
            shown, np.column_stack((np.arange(5) / 4, u[:, site])), rtol=0, atol=5.01e-8
        )
        if width == 1280 or j == len(data["frames"]) - 1:
            downloads(page, data, j)
            history(page, data, site)
    page.click("#zoom")
    assert page.get_attribute("#zoom", "aria-pressed") == "true"
    page.click("#section")
    page.click("#zoom")
    page.select_option("#mode", "inc")
    page.fill("#pick", "1599")
    page.press("#pick", "Enter")
    assert "1599" in page.inner_text("#point")
    rows = csv_rows(page, "#series", len(data["frames"]))
    curve = [unpack(f, "materials")[1598, 0] for f in data["frames"]]
    close(rows, "value", 100 * np.diff([0, *curve]))
    page.select_option("#ref", "138")
    assert "138" in page.inner_text("#point")
    page.locator("#history button").first.click()
    assert page.is_disabled("#prev")
    if len(data["frames"]) > 1:
        page.click("#next")
        page.click("#prev")
        assert page.is_disabled("#prev")
    assert not errors, errors
    print(
        width,
        len(data["frames"]),
        "frames, six modes, five planes, offline CSV OK",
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
    with sync_playwright() as p:
        browser = p.chromium.launch(executable_path=args.browser, headless=True)
        for w in (1280, 375, 320):
            page = browser.new_page(offline=True, viewport={"width": w, "height": 900})
            inspect(page, path, data, w)
            page.close()
        browser.close()
