"""Check the full-width offline display and every displacement-gap CSV row."""

import argparse
import base64
import csv
import math
from itertools import combinations
from pathlib import Path
from tempfile import TemporaryDirectory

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


def inspect_history(page, data, kind):
    i = int(page.input_value("#pick")) - 1
    frames = data["frames"]
    buttons = page.locator("#series button")
    assert buttons.count() == len(frames)
    assert page.inner_text("#point") in page.inner_text("#seriesTitle")
    with page.expect_download() as d:
        page.click("#saveHistory")
    assert d.value.suggested_filename == f"slope-position-{i + 1}-{kind}.csv"
    with d.value.path().open(encoding="ascii", newline="") as f:
        rows = list(csv.DictReader(f))
    assert len(rows) == len(frames) * 5
    peaks = []
    for j, frame in enumerate(frames):
        full = array(frame["field"])
        half = array(frame["half"])[[0, 1, 2, 1, 0]] if frame["half"] else None
        missing = kind == "half" and half is None
        button = buttons.nth(j)
        assert button.is_disabled() == missing
        if missing:
            assert "比較なし" in button.inner_text()
            peaks.append(0)
        else:
            pairs, values = scores(frame, kind)
            peaks.append(max(values[:, i]))
            button.click()
            assert page.input_value("#stage") == str(j)
            assert int(page.input_value("#pick")) == i + 1
            assert page.input_value("#metric") == kind
            assert button.get_attribute("aria-current") == "true"
            assert (
                page.inner_text("#value") == button.locator("span").nth(3).inner_text()
            )
        for k in range(5):
            row = rows[j * 5 + k]
            assert row["source"] == str(frame["source"])
            assert row["audit_sha256"] == frame["audit"]
            assert float(row["gravity_fraction"]) == frame["gravity"]
            assert int(row["position"]) == i + 1
            assert int(row["reference_node"] or "0") == data["reference"][i]
            assert [float(row[col]) for col in ("x_m", "z_m")] == data["xz"][i]
            assert float(row["depth_m"]) == k / 4
            for axis, name in enumerate(("ux_mm", "uz_mm")):
                assert float(row[name]) == full[k, i, axis] * 1000
                value = row["reflected_" + name]
                if half is None:
                    assert value == "" and row["same_steps"] == ""
                else:
                    assert float(value) == half[k, i, axis] * 1000
                    assert row["same_steps"] == str(frame["same_steps"]).lower()
            assert row["comparison"] == kind
            cols = ("max_difference_um", "depth_a_m", "depth_b_m")
            if missing:
                assert all(row[col] == "" for col in cols)
            else:
                v, a, b = (float(row[col]) for col in cols)
                assert math.isclose(v, peaks[-1], rel_tol=1e-12)
                assert math.isclose(
                    v, values[pairs.index((4 * a, 4 * b)), i], rel_tol=1e-12
                )
    widths = page.locator(".track").evaluate_all(
        "(bars) => bars.map(b => [b.getBoundingClientRect().width,"
        "b.firstChild.getBoundingClientRect().width])"
    )
    for val, (track, width) in zip(peaks, widths, strict=True):
        # Chromium lays out fractional CSS lengths in 1/64 pixel units.
        assert track > 0 and abs(width - track * val / (max(peaks) or 1)) <= 1 / 64


def inspect_unmatched(page, data):
    # Only a test fixture. The checked report and its sources stay unchanged.
    first, second = data["frames"][:2]
    missing = {**second, "half": None, "same_steps": None}
    partial = {**data, "frames": [first, missing]}
    with TemporaryDirectory() as tmp:
        path = Path(tmp) / "unmatched.html"
        path.write_bytes(render(partial))
        page.goto(path.as_uri())
        page.select_option("#stage", "0")
        page.select_option("#metric", "half")
        inspect_history(page, partial, "half")
        page.select_option("#stage", "1")
        assert page.input_value("#metric") == "three"
        assert page.inner_text("#halfPeak") == "比較なし"
        inspect_history(page, partial, "three")


def material_value(v):
    if v and abs(v) < 0.001:
        return f"{v:.4e}".replace("e-0", "e-")
    return f"{v:.6f}"


def inspect(page, data, width):
    page.goto(PAGE.resolve().as_uri())
    page.wait_for_selector("#value:not(:empty)")
    refs = [i for i, n in enumerate(data["reference"]) if n]
    for j, frame in enumerate(data["frames"]):
        page.select_option("#stage", str(j))
        assert page.locator("#source").text_content() == frame["audit"]
        assert page.locator("#boundHash").text_content() == frame["bound_audit"]
        extra = frame.get("selective")
        peak = extra["intersection"] if extra else frame["peak"]
        assert page.locator("#extraProof").is_visible() == bool(extra)
        assert page.locator("#extraHash").text_content() == (
            extra["audit"] if extra else ""
        )
        if extra:
            assert f"{extra['peak']['bisections']} 回の細分" in page.inner_text(
                "#detail"
            )
            assert (
                f"{frame['peak']['rounded_mesh_ceil_pm'] / 1e6:.6f} µm"
                in page.inner_text("#detail")
            )
        assert (
            page.inner_text("#boundedGap")
            == f"{peak['rounded_mesh_ceil_pm'] / 1e6:.6f} µm"
        )
        assert page.inner_text("#yielded") == f"{100 * frame['plastic']:.3f}%"
        report = frame.get("material")
        assert page.locator("#material").is_visible() == bool(report)
        assert page.locator("#materialHash").text_content() == (
            report["audit"] if report else ""
        )
        if report:
            m = report["against_reflection"]
            assert page.inner_text("#branches") == f"{m['return_mismatches']} 点"
            assert (
                page.inner_text("#active")
                == f"{m['positive_only_full'] + m['positive_only_reflected']} 点"
            )
            assert "259,200" in page.inner_text("#materialIntro")
            assert "129,600" in page.inner_text("#internal")
            assert (
                page.inner_text("#stressGap")
                == material_value(m["max_stress_component_kpa"]) + " kPa"
            )
            work = page.inner_text("#workGap").split(" kN·m")
            assert len(work) == 3
            assert work[0].endswith(
                " " + material_value(m["work_signed_difference_kn_m"])
            )
            assert work[1].endswith(
                " " + material_value(m["work_absolute_difference_kn_m"])
            )
            if frame["source"] == 8:
                assert page.inner_text("#stressGap") == "0.149531 kPa"
                assert "yy 成分" in page.inner_text("#materialDetail")
                assert "7.3071e-4 kN·m" in page.inner_text("#workGap")
        else:
            assert not page.locator("#branches").text_content()
        source = frame["peak"]
        if source["nominal_floor_pm"] < peak["nominal_floor_pm"]:
            source = extra["peak"]
        if source["witness"]:
            assert f"区画 {source['witness']['prism']} " in page.inner_text("#detail")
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
        else:
            result = page.inner_text("#result")
            assert frame["source"] == "final" and frame["gravity"] == 1
            assert "全重力と保持を確認" in result and "未判定" not in result
            metrics = frame["metrics"]
            for label, fraction in (
                (
                    "相対 L² 誤差の最大",
                    max(metrics["displacement_sample_relative_L2_per_depth"].values()),
                ),
                (
                    "最大変位誤差",
                    metrics["maximum_displacement_error_over_reference_max"],
                ),
                ("奥行き差", metrics["depth_displacement_variation_over_max"]),
            ):
                number = f"{100 * fraction:.8f}".rstrip("0").rstrip(".")
                assert f"{label} {number}%" in result
            assert "5%、10%、1%" in result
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
    if width == 1280:
        for kind in ("three", "five", "mirror", "half"):
            page.select_option("#stage", "0")
            page.select_option("#metric", kind)
            page.click("#peak")
            inspect_history(page, data, kind)
        inspect_unmatched(page, data)
    else:
        page.locator("#series button").last.click()
        assert page.input_value("#stage") == str(len(data["frames"]) - 1)
        assert int(page.input_value("#pick")) == extra
        assert page.evaluate("document.documentElement.scrollWidth<=innerWidth")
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
