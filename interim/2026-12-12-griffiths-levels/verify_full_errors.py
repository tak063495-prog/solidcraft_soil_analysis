"""Exercise all comparison modes and reconcile each exported row offline."""

import argparse
import csv
from itertools import combinations
from pathlib import Path

import numpy as np
from full_errors import PAGE, build, render
from playwright.sync_api import sync_playwright

KEYS = ("max_error_um", "gap_um", "mse_um2", "mean_error_sq_um2", "scatter_um2")


def cross_check(case, ref):
    # Reconstruct from millimetres. Pairwise distances give an independent
    # identity for the population variance of three vectors.
    field = np.asarray(case["planes_mm"])
    residual = 1000 * (field - ref)
    lengths = np.linalg.norm(residual, axis=-1)
    diffs = np.array(
        [
            np.linalg.norm(field[i] - field[j], axis=1) * 1000
            for i, j in combinations(range(3), 2)
        ]
    )
    check = [
        lengths.max(0),
        diffs.max(0),
        (lengths**2).mean(0),
        np.linalg.norm(residual.mean(0), axis=1) ** 2,
        (diffs**2).sum(0) / 9,
    ]
    for k, v in zip(KEYS, check, strict=True):
        np.testing.assert_allclose(case[k], v, rtol=2e-11, atol=2e-10)


def export(page, data, pair, subset, ids, deltas):
    with page.expect_download() as d:
        page.click("#csv")
    assert d.value.suggested_filename == f"errors-{pair}-{subset}.csv"
    with d.value.path().open(encoding="ascii", newline="") as f:
        rows = list(csv.DictReader(f))
    assert len(rows) == 3 * len(ids)
    for row, (i, j) in zip(rows, ((i, j) for i in ids for j in range(3)), strict=True):
        assert int(row["node"]) == i + 1 and float(row["depth_m"]) == j / 2
        assert [float(row[k]) for k in ("x_m", "z_m")] == data["xz"][i]
        assert [float(row["reference_" + k + "_mm"]) for k in ("ux", "uz")] == data[
            "target_mm"
        ][i]
        for prefix, key in zip("ab", pair.split("-"), strict=True):
            case = data["cases"][key]
            assert row["case_" + prefix] == key
            assert row[prefix + "_sha256"] == case["audit"]
            assert [float(row[prefix + "_" + k + "_mm"]) for k in ("ux", "uz")] == case[
                "planes_mm"
            ][j][i]
        for k in KEYS:
            assert float(row["delta_" + k]) == deltas[k][i]
    return len(rows)


def inspect(page, data, width):
    page.goto(PAGE.resolve().as_uri())
    page.wait_for_selector("#delta:not(:empty)")
    pairs = ["one-reflected"]
    if "full" in data["cases"]:
        pairs += ["one-full", "reflected-full"]
        assert page.input_value("#pair") == "one-full"
    else:
        assert "独立解はこの比較に含めていません" in page.inner_text("#note")
    assert page.locator("#pair option").count() == len(pairs)
    count = 0
    for pair in pairs:
        page.select_option("#pair", pair)
        a, b = [data["cases"][k] for k in pair.split("-")]
        deltas = {k: np.subtract(b[k], a[k]) for k in KEYS}
        gap, err = deltas["gap_um"], deltas["max_error_um"]
        cards = page.inner_text("#scores")
        assert page.locator("#scores strong").count() == 3
        for subset, ids in [
            ("all", np.arange(661)),
            ("opposed", np.flatnonzero((gap < 0) & (err > 0))),
            ("both", np.flatnonzero((gap < 0) & (err < 0))),
        ]:
            if not len(ids):
                assert page.locator(f'#subset option[value="{subset}"]').is_disabled()
                continue
            page.select_option("#subset", subset)
            for k in KEYS:
                page.select_option("#measure", k)
                values = deltas[k][ids]
                for button, pick, sign in [
                    ("#less", np.argmin, -1),
                    ("#more", np.argmax, 1),
                ]:
                    index = ids[pick(values)]
                    if sign * deltas[k][index] <= 0:
                        assert page.locator(button).is_disabled()
                        continue
                    page.click(button)
                    assert int(page.input_value("#node")) == index + 1
                    assert page.inner_text("#delta").endswith(
                        "µm²" if k.endswith("2") else "µm"
                    )
                    assert page.locator("#planes tr").count() == 6
                    assert page.locator("#local .highlight").count() == 1
                    assert page.evaluate(
                        "document.documentElement.scrollWidth<=innerWidth"
                    )
            page.click("#gap")
            assert (
                int(page.input_value("#node"))
                == ids[np.argmax(np.array(b["gap_um"])[ids])] + 1
            )
            assert page.inner_text("#scores") == cards
            if width == 1280:
                count += export(page, data, pair, subset, ids, deltas)
        page.fill("#node", "1")
        page.press("#node", "Tab")
        assert page.input_value("#subset") == "all"
        assert page.locator("#prev").is_disabled()
        page.click("#next")
        assert page.input_value("#node") == "2"
        page.locator("#map").click()
        assert int(page.input_value("#node")) > 2
        page.select_option("#measure", "max_error_um")
    print(width, "px", len(pairs), "comparisons", count, "CSV rows", flush=True)


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("edge", type=Path)
    cli.add_argument("--full", action="store_true")
    args = cli.parse_args()
    data = build(args.full)
    if not __debug__ or PAGE.read_bytes() != render(data):
        raise ValueError("changed comparison or assertions disabled")
    for case in data["cases"].values():
        cross_check(case, np.asarray(data["target_mm"]))
    errors = []
    with sync_playwright() as pw:
        browser = pw.chromium.launch(executable_path=args.edge, headless=True)
        for width in (1280, 375, 320):
            page = browser.new_page(
                offline=True, viewport={"width": width, "height": 900}
            )
            page.set_default_timeout(6000)
            page.on("pageerror", lambda e: errors.append(str(e)))
            page.on(
                "request",
                lambda r: (
                    errors.append(r.url)
                    if r.url.startswith(("http:", "https:"))
                    else None
                ),
            )
            inspect(page, data, width)
            page.close()
        browser.close()
    assert not errors, errors
