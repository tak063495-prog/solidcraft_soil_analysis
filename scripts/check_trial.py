"""Check a trusted, locally built trial. Optionally exercise its solver or offline UI."""

import argparse
import base64
import csv
import io
import json
import math
import re
import struct
import subprocess
import tempfile
import zipfile
from pathlib import Path

if __package__:
    from . import (
        check_trial_attempts,
        check_trial_beta,
        check_trial_changes,
        check_trial_events,
        check_trial_guide,
        check_trial_inputs,
        check_trial_joint,
        check_trial_movement,
        check_trial_profile,
        check_trial_retries,
        check_trial_seam,
        check_trial_sheet,
        check_trial_strain,
        check_trial_validation,
        check_trial_volume,
    )
    from . import trial_pack as pack
else:
    import check_trial_attempts
    import check_trial_beta
    import check_trial_changes
    import check_trial_events
    import check_trial_guide
    import check_trial_inputs
    import check_trial_joint
    import check_trial_movement
    import check_trial_profile
    import check_trial_retries
    import check_trial_seam
    import check_trial_sheet
    import check_trial_strain
    import check_trial_validation
    import check_trial_volume
    import trial_pack as pack


def contact_files(folder):
    home = (folder / "index.html").read_text(encoding="utf8")
    for version in pack.trial_contact.LEGACY:
        if f'<span class="tag">{pack.trial_release.label(version)}</span>' in home:
            return pack.trial_contact.contents(
                legacy_menu=(folder / "contact/index.html").read_bytes(),
                version=version,
            )
    return pack.trial_contact.contents()


BETA_TAG = '<span class="tag">ベータ版 1</span>'
RELEASE_TAG = '<span class="tag">1.0</span>'
CURRENT_TAG = f'<span class="tag">{pack.trial_release.CURRENT}</span>'


def has_result_reader(home):
    return BETA_TAG in home or RELEASE_TAG in home or CURRENT_TAG in home


def fine_files(folder):
    home = (folder / "index.html").read_text(encoding="utf8")
    independent = has_result_reader(home) or any(
        f'<span class="tag">試用版 {v}</span>' in home
        for v in (
            "1.8",
            "1.9",
            "1.9.1",
            "1.10",
            "1.11",
            "1.12",
            "1.13",
            "1.14",
            "1.15",
            "1.16",
            "1.17",
            "1.18",
            "1.19",
            "1.20",
            "1.21",
            "1.22",
            "1.23",
            "1.24",
            "1.25",
            "1.26",
        )
    )
    rules = has_result_reader(home) or any(
        f'<span class="tag">試用版 {v}</span>' in home
        for v in (
            "1.10",
            "1.11",
            "1.12",
            "1.13",
            "1.14",
            "1.15",
            "1.16",
            "1.17",
            "1.18",
            "1.19",
            "1.20",
            "1.21",
            "1.22",
            "1.23",
            "1.24",
            "1.25",
            "1.26",
        )
    )
    if rules:
        assert home.count('href="contact/c02/history-rules.html"') == 1
    onset = rules or '<span class="tag">試用版 1.9.1</span>' in home
    if onset:
        assert home.count('href="contact/c02/onset.html"') == 1
    if onset or '<span class="tag">試用版 1.9</span>' in home:
        assert home.count('href="contact/c02/reload-quarter.html"') == 1
    if not independent and '<span class="tag">試用版 1.7</span>' not in home:
        return {}
    variance = has_result_reader(home) or any(
        f'<span class="tag">試用版 {v}</span>' in home
        for v in ("1.20", "1.21", "1.22", "1.23", "1.24", "1.25", "1.26")
    )
    if variance:
        assert home.count('href="slope/depth-variance.html"') == 1
    if independent:
        assert home.count('href="slope/full-results.html"') == 1
    return dict(
        pack.trial_slope.fine_reports(
            (folder / "slope/index.html").read_bytes(),
            independent=independent,
            variance=variance,
        )
    )


def check_files(folder):
    expected = {"index.html", "はじめに.txt", pack.LAUNCHER, "bin/" + pack.SOLVER}
    contact = (folder / "contact").exists()
    home = (folder / "index.html").read_text(encoding="utf-8")
    fine = fine_files(folder)
    if 'id="validation"' in home or "検証ベータ 2" in home:
        assert home.count('href="validation.html"') == 1
        actual = (folder / "validation.html").read_bytes()
        if "<b>検証ベータ 2</b>" in home:
            assert pack.sha(actual) == check_trial_validation.ARCHIVED_BETA2
        elif "<b>検証ベータ 2.1</b>" in home:
            assert pack.sha(actual) == check_trial_validation.ARCHIVED_BETA21
        elif "<b>検証ベータ 2.2</b>" in home:
            assert pack.sha(actual) == check_trial_validation.ARCHIVED_BETA22
        elif "<b>検証ベータ 2.3</b>" in home:
            assert pack.sha(actual) == check_trial_validation.ARCHIVED_BETA23
        elif "<b>検証ベータ 2.4</b>" in home:
            assert pack.sha(actual) == check_trial_validation.ARCHIVED_BETA24
        elif "<b>検証ベータ 2.5</b>" in home:
            assert pack.sha(actual) == check_trial_validation.ARCHIVED_BETA25
        elif "<b>検証ベータ 2.6</b>" in home:
            assert pack.sha(actual) == check_trial_validation.ARCHIVED_BETA26
        elif "<b>検証ベータ 2.7</b>" in home:
            assert pack.sha(actual) == check_trial_validation.ARCHIVED_BETA27
        elif "<b>検証ベータ 2.8</b>" in home:
            assert pack.sha(actual) == check_trial_validation.ARCHIVED_BETA28
        elif "<b>検証ベータ 2.9</b>" in home:
            assert pack.sha(actual) == check_trial_validation.ARCHIVED_BETA29
        elif "<b>検証ベータ 2.10</b>" in home:
            assert pack.sha(actual) == check_trial_validation.ARCHIVED_BETA210
            assert (folder / "はじめに.txt").read_text(encoding="utf8").splitlines()[0].endswith("検証ベータ 2.10")
        elif "<b>検証ベータ 2.11</b>" in home:
            assert pack.sha(actual) == check_trial_validation.ARCHIVED_BETA211
            assert (folder / "はじめに.txt").read_text(encoding="utf8").splitlines()[0].endswith("検証ベータ 2.11")
        elif "<b>検証ベータ 2.12</b>" in home:
            assert pack.sha(actual) == check_trial_validation.ARCHIVED_BETA212
            assert (folder / "はじめに.txt").read_text(encoding="utf8").splitlines()[0].endswith("検証ベータ 2.12")
        else:
            assert (
                "<b>検証ベータ 2.13</b>" in home
                and (folder / "はじめに.txt").read_text(encoding="utf8").splitlines()[0].endswith("検証ベータ 2.13")
                and actual == pack.trial_validation.render()
            )
        expected.add("validation.html")
    beta = has_result_reader(home)
    if beta:
        check_trial_beta.validate_reader(home, pressure_catalog(folder))
    guide = beta or '<span class="tag">試用版 1.26</span>' in home
    if guide:
        assert (pack.HERE / "trial_guide.js").read_text(encoding="utf8") in home
        for id_ in (
            "guideStart",
            "guidePick",
            "guideA",
            "guideB",
            "guidePrev",
            "guideNext",
            "guideClose",
            "guideDelta",
        ):
            assert home.count(f'id="{id_}"') == 1
    retries = guide or '<span class="tag">試用版 1.25</span>' in home
    events = retries or '<span class="tag">試用版 1.24</span>' in home
    attempts = events or '<span class="tag">試用版 1.23</span>' in home
    volume = attempts or '<span class="tag">試用版 1.22</span>' in home
    strain = volume or '<span class="tag">試用版 1.21</span>' in home
    sheet = strain or '<span class="tag">試用版 1.20</span>' in home
    if sheet:
        if beta:
            release = (
                "beta-1"
                if BETA_TAG in home
                else "1.0"
                if RELEASE_TAG in home
                else pack.trial_release.CURRENT
            )
        else:
            (release,) = re.findall(r'<span class="tag">試用版 ([0-9.]+)</span>', home)
        assert home.count('id="sheetLink"') == 1
        expected.add("sheet.html")
        (data,) = re.findall(r"^const samples=(.+);$", home, re.MULTILINE)
        assert (folder / "sheet.html").read_bytes() == pack.trial_sheet.render(
            json.loads(data), version=release
        )
        if strain:
            expected.add("strain.html")
            assert home.count('id="strainLink"') == 1
            assert (folder / "strain.html").read_bytes() == pack.trial_strain.render(
                json.loads(data), version=release
            )
        if volume:
            expected.add("volume.html")
            assert home.count('id="volumeLink"') == 1
            assert (folder / "volume.html").read_bytes() == pack.trial_volume.render(
                json.loads(data), version=release
            )
        if attempts:
            expected.add("attempts.html")
            assert home.count('id="attemptsLink"') == 1
            raw = (folder / "attempts.html").read_bytes()
            assert home.count(f'data-sha256="{pack.sha(raw)}"') == 1
            records = check_trial_attempts.read(folder)
            assert raw == pack.trial_attempts.render(records, version=release)
            check_trial_attempts.compare_counts(json.loads(data), records)
            if retries:
                expected.add("retries.html")
                assert home.count('id="retryLink"') == 1
                assert (
                    folder / "retries.html"
                ).read_bytes() == pack.trial_retries.render(records, version=release)
            if events:
                expected.add("events.html")
                assert home.count('id="eventLink"') == 1
                assert (
                    folder / "events.html"
                ).read_bytes() == pack.trial_events.render(
                    records, folder, version=release
                )
    joint = sheet or '<span class="tag">試用版 1.19</span>' in home
    version = release if sheet else "1.19" if joint else "1.18"
    if joint:
        assert home.count('id="jointLink"') == 1
        expected.add("joint.html")
        assert (folder / "joint.html").read_bytes() == pack.trial_joint.render(
            folder, version=version
        )
    seam = joint or '<span class="tag">試用版 1.18</span>' in home
    if seam:
        assert home.count('id="seamLink"') == 1
        expected.add("seam.html")
        (data,) = re.findall(r"^const samples=(.+);$", home, re.MULTILINE)
        assert (folder / "seam.html").read_bytes() == pack.trial_seam.render(
            json.loads(data), version=version
        )
    profiles = seam or '<span class="tag">試用版 1.17</span>' in home
    movement = profiles or '<span class="tag">試用版 1.16</span>' in home
    if profiles:
        pressure = (folder / "pressure.html").read_text(encoding="utf8")
        assert 'id="profiles"' in pressure
        assert (pack.HERE / "trial_profile.js").read_text(encoding="utf8") in pressure
    if movement:
        for element in (
            "movement",
            "moveNode",
            "moveCsv",
            "historyCsv",
            "deform",
            "moveTable",
            "moveHistory",
        ):
            assert home.count(f'id="{element}"') == 1
        assert (pack.HERE / "trial_movement.js").read_text(encoding="utf-8") in home
    inputs = movement or '<span class="tag">試用版 1.15</span>' in home
    if inputs:
        for element in (
            "inputs",
            "condition",
            "nodeId",
            "nodeSet",
            "nodeCsv",
            "meshView",
            "parameters",
        ):
            assert home.count(f'id="{element}"') == 1
        assert (pack.HERE / "trial_inputs.js").read_text(encoding="utf-8") in home
    chain = inputs or '<span class="tag">試用版 1.14</span>' in home
    if chain:
        view = (
            "chain-depth"
            if guide
            else "chain-gram"
            if events
            else "chain-detail"
            if strain
            else "chain-resumed"
            if seam
            else "chain-range"
            if movement
            else "chain-view"
        )
        assert home.count(f'href="contact/c02/{view}.html"') == 1
    changes = chain or '<span class="tag">試用版 1.13</span>' in home
    if changes:
        assert home.count('href="contact/c02/face-balance.html"') == 1
        for id_ in (
            "changes",
            "fromStage",
            "toStage",
            "changeCsv",
            "swap",
            "useCurrent",
        ):
            assert home.count(f'id="{id_}"') == 1
    tour = changes or '<span class="tag">試用版 1.12</span>' in home
    if tour:
        assert home.count('href="tangent.html"') == 1
        assert (folder / "tangent.html").read_bytes() == pack.tangent_page()
        expected.add("tangent.html")
        (payload,) = re.findall(r"^const samples=(.+);$", home, re.MULTILINE)
        if movement:
            samples = json.loads(payload)
            assert [s["id"] for s in samples] == list(pack.SAMPLES)
            assert all(len(s["displacements_m"]) == len(s["frames"]) for s in samples)
        (encoded,) = re.findall(
            r'id="allCsv" href="data:text/csv;base64,([^"]+)"', home
        )
        assert base64.b64decode(encoded, validate=True) == pack.all_stages_csv(
            json.loads(payload)
        )
    if tour or '<span class="tag">試用版 1.11</span>' in home:
        assert home.count('href="material.html"') == 1
        report = (
            "shear-floor"
            if changes
            else "recontact-bridge"
            if tour
            else "closed-loading"
        )
        assert home.count(f'href="contact/c01/{report}.html"') == 1
        expected.add("material.html")
        assert (folder / "material.html").read_bytes() == pack.material_page()
    if fine:
        assert contact and 'href="slope/index.html"' in home
        for name, body in fine.items():
            expected.add("slope/" + name)
            assert (folder / "slope" / name).read_bytes() == body
    if contact or 'href="contact/index.html"' in home:
        assert contact and 'href="contact/index.html"' in home
        for name, body in contact_files(folder).items():
            expected.add("contact/" + name)
            assert (folder / "contact" / name).read_bytes() == body
    if (folder / "slope").exists():
        expected.add("slope/index.html")
        expected.update("slope/" + name for name in pack.SLOPE_REPORTS)
        slope_catalog(folder)
    if (folder / "pressure.html").is_file():
        expected.add("pressure.html")
        for rows in pressure_catalog(folder).values():
            expected.update(row["report"] for row in rows if "report" in row)
    for sample in pack.SAMPLES:
        expected.update(
            sample + "/" + file
            for file in (
                "report.html",
                "stage-summary.csv",
                "mesh.json",
                "ground.json",
                "stages.json",
            )
        )
    assert expected == {
        p.relative_to(folder).as_posix() for p in folder.rglob("*") if p.is_file()
    }
    with zipfile.ZipFile(folder.with_suffix(".zip")) as archive:
        assert len(archive.namelist()) == len(expected)
        for name in expected:
            assert (folder / name).read_bytes() == archive.read(
                folder.name + "/" + name
            )
    subprocess.run([folder / pack.LAUNCHER, "--check"], check=True)


def verify_displacements(folder, row, result):
    if "displacements_m" not in row:
        return
    if (folder / "attempts.html").is_file():
        check_trial_attempts.verify_result(folder, row, json.loads(result))
    if (folder / "joint.html").is_file() and row["id"] in pack.trial_joint.CASES:
        pack.trial_joint.verify_result(
            pack.trial_joint.case(folder, row["id"]), json.loads(result)
        )
    mesh = json.loads((folder / row["id"] / "mesh.json").read_bytes())
    if (
        pack.nodal_fields(json.loads(result), row["frames"], mesh)
        != row["displacements_m"]
    ):
        raise ValueError("different stage displacement field")


def rerun(folder, output):
    home = (folder / "index.html").read_text(encoding="utf8")
    (raw,) = re.findall(r"^const samples=(.+);$", home, re.MULTILINE)
    rows = {s["id"]: s for s in json.loads(raw)}
    for sample in pack.SAMPLES:
        dest = output / sample
        cmd = [folder / pack.LAUNCHER, "--verify", sample, dest]
        subprocess.run(cmd, check=True)
        result = (dest / "stage-results.json").read_bytes()
        log = (dest / "run.txt").read_text(encoding="utf-8-sig")
        assert f"{sample}  MATCH" in log
        assert log.count(pack.fingerprint(result)) == 2
        assert json.loads(result)["complete"] is True
        verify_displacements(folder, rows[sample], result)
        assert subprocess.run(cmd, check=False, capture_output=True).returncode != 0
        assert (dest / "stage-results.json").read_bytes() == result
        print(sample, "matched; existing output protected", flush=True)


def check_saved(folder, output):
    """Compare an existing replay to this build without overwriting any runs."""
    html = (folder / "index.html").read_text(encoding="utf8")
    (raw,) = re.findall(r"^const samples=(.+);$", html, re.MULTILINE)
    samples = json.loads(raw)
    assert [s["id"] for s in samples] == list(pack.SAMPLES)
    expected = [(s["id"], s) for s in samples]
    if (folder / "pressure.html").is_file():
        for key, rows in pressure_catalog(folder).items():
            expected.extend((f"{key}-{i}", row) for i, row in enumerate(rows, 1))
    for name, row in expected:
        saved = output / name
        result = (saved / "stage-results.json").read_bytes()
        if pack.fingerprint(result) != row["fingerprint"]:
            raise ValueError(f"{name}: saved result differs from catalog")
        verify_displacements(folder, row, result)
        if "profile_mm" in row:
            key = name.rsplit("-", 1)[0]
            mesh = json.loads((folder / key / "mesh.json").read_bytes())
            assert (
                pack.trial_pressure.settlement_profile(json.loads(result), mesh)
                == row["profile_mm"]
            )
        if "deck" in row and (saved / "stages.json").read_bytes() != base64.b64decode(
            row["deck"], validate=True
        ):
            raise ValueError(f"{name}: saved pressure input differs from catalog")
    print(len(expected), "saved results matched", flush=True)


def changed_inputs(folder):
    with tempfile.TemporaryDirectory() as directory:
        target = Path(directory) / "検査 用" / folder.name
        with zipfile.ZipFile(folder.with_suffix(".zip")) as archive:
            archive.extractall(target.parent)
        launcher = target / pack.LAUNCHER
        subprocess.run([launcher, "--check"], check=True)
        files = [
            "index.html",
            "はじめに.txt",
            "Column/mesh.json",
            "Column/ground.json",
            "Column/stages.json",
            "Column/report.html",
            "bin/" + pack.SOLVER,
        ]
        if (target / "validation.html").is_file():
            files.append("validation.html")
        if (target / "pressure.html").is_file():
            files.append("pressure.html")
        if (target / "Column/load-2.50.html").is_file():
            files.append("Column/load-2.50.html")
        if (target / "slope").is_dir():
            files.extend(
                "slope/" + name
                for name in ("index.html", *pack.SLOPE_REPORTS, *fine_files(target))
            )
        if (target / "contact").is_dir():
            files.extend("contact/" + name for name in contact_files(target))
        if (target / "material.html").is_file():
            files.append("material.html")
        if (target / "strain.html").is_file():
            files.append("strain.html")
        if (target / "volume.html").is_file():
            files.append("volume.html")
        if (target / "attempts.html").is_file():
            files.append("attempts.html")
        if (target / "events.html").is_file():
            files.append("events.html")
        if (target / "retries.html").is_file():
            files.append("retries.html")
        if (target / "sheet.html").is_file():
            files.append("sheet.html")
        if (target / "joint.html").is_file():
            files.append("joint.html")
        if (target / "seam.html").is_file():
            files.append("seam.html")
        if (target / "tangent.html").is_file():
            files.append("tangent.html")
        for file in files:
            path = target / file
            original = path.read_bytes()
            path.write_bytes(original + b" ")
            assert (
                subprocess.run(
                    [launcher, "--check"], check=False, capture_output=True
                ).returncode
                != 0
            )
            if file.startswith(("slope/", "contact/")) or file in (
                "index.html",
                "はじめに.txt",
                "validation.html",
                "material.html",
                "tangent.html",
                "seam.html",
                "joint.html",
                "sheet.html",
                "strain.html",
                "volume.html",
                "attempts.html",
                "events.html",
                "retries.html",
            ):
                # The other five samples do not consume these read-only files.
                path.write_bytes(original)
                continue
            dest = target.parent / "出力"
            assert (
                subprocess.run(
                    [launcher, "--verify-pressure", "Column", "2.5", dest]
                    if file in ("pressure.html", "Column/load-2.50.html")
                    else [launcher, "--verify", "Column", dest],
                    check=False,
                    capture_output=True,
                ).returncode
                != 0
            )
            assert not dest.exists()
            path.write_bytes(original)
        subprocess.run([launcher, "--check"], check=True)
        print("Changed files rejected")


def contact_rows(folder):
    left, right = [], []
    for name, rows in (("WetCycle", left), ("WetRefined", right)):
        with (folder / name / "stage-summary.csv").open(
            encoding="utf8", newline=""
        ) as stream:
            rows.extend(csv.DictReader(stream))
    return list(zip(left, right, strict=True))


def inspect_pair(page, folder, sample, frames):
    panel = page.locator("#comparison")
    paired = sample in ("WetCycle", "WetRefined")
    if not paired:
        assert panel.is_hidden()
        return
    assert panel.is_visible()
    if panel.get_attribute("open") is None:
        panel.locator("summary").click()
    other = "WetCycle" if sample == "WetRefined" else "WetRefined"
    for i, (left, right) in enumerate(frames):
        page.locator("#graph button").nth(i).click()
        assert (
            page.locator("#pairStage").inner_text()
            == page.locator("#stage").inner_text()
        )
        assert page.evaluate("document.documentElement.scrollWidth <= innerWidth")
        rows = page.locator("#pairRows tr")
        assert rows.count() == len(pack.CONTACT_METRICS)
        values = rows.evaluate_all(
            "rows => rows.map(r=>Array.from(r.querySelectorAll('td'),c=>[c.title, c.innerText]))"
        )
        for (key, _, unit), row in zip(pack.CONTACT_METRICS, values, strict=True):
            x, y = float(left[key]), float(right[key])
            assert [float(title.split()[0]) for title, _ in row] == [x, y, y - x]
            diff = float(row[2][1].replace("−", "-"))
            assert abs(diff - (y - x)) <= abs(y - x) * 0.005
            assert row[2][0].endswith("ポイント" if unit == "%" else unit)
        for target in (other, sample):
            page.locator("#switchPair").click()
            assert (
                page.locator("#report").get_attribute("href")
                == f"{target}/report.html?step={i}"
            )
            assert (
                page.locator("#samples button[aria-pressed=true] strong").inner_text()
                == pack.SAMPLES[target][0]
            )
            assert (
                page.locator("#graph button").nth(i).get_attribute("aria-pressed")
                == "true"
            )
    if sample == "WetCycle":
        with page.expect_download() as download:
            page.locator("#pairCsv").click()
        with download.value.path().open(encoding="utf8", newline="") as stream:
            records = list(csv.DictReader(stream))
        assert len(records) == 7 * len(pack.CONTACT_METRICS)
        stages = (
            "initial_equilibrated",
            "shear",
            "open",
            "recontact",
            "reverse",
            "reload",
            "return",
        )
        for i, (left, right) in enumerate(frames):
            for j, (key, _, unit) in enumerate(pack.CONTACT_METRICS):
                entry = records[i * len(pack.CONTACT_METRICS) + j]
                assert entry["frame_index"] == str(i) and entry["stage"] == stages[i]
                assert entry["metric"] == key and entry["unit"] == unit
                assert entry["difference_unit"] == ("pp" if unit == "%" else unit)
                x, y = float(left[key]), float(right[key])
                assert float(entry["WetCycle"]) == x and float(entry["WetRefined"]) == y
                assert float(entry["refined_minus_cycle"]) == y - x


def slope_catalog(folder):
    source = folder / "slope"
    text = (source / "index.html").read_text(encoding="utf8")
    token = '<script type="application/json" id="history">'
    assert text.count(token) == 1
    data = json.loads(text.split(token)[1].split("</script>", 1)[0])
    info = data["info"]
    assert info == json.loads((pack.SLOPE / "depth-history.json").read_bytes())
    points = data["points"]
    rows = base64.b64decode(data["fields"], validate=True)
    assert len(rows) == 29 * 3321 * 3 * 2 * 8 and len(points) == 3321
    assert pack.sha(rows) == info["field_sha256"]
    assert (
        pack.sha(json.dumps(points, sort_keys=True, separators=(",", ":")).encode())
        == info["sites_sha256"]
    )
    for name in pack.SLOPE_REPORTS:
        assert pack.sha((source / name).read_bytes()) == info["links"][name]
    return info, points, rows


def check_depth_csv(rows, catalog, indices):
    info, points, data = catalog
    assert len(rows) == len(indices) + 1 and len(rows[0]) == 18
    for row, (t, i) in zip(rows[1:], indices, strict=True):
        s = points[i]
        step = info["steps"][t]
        assert row[:2] == [str(step["step"]), str(s["ref"] or "")]
        assert list(map(float, row[2:4])) == [s["x"], s["z"]]
        assert list(map(int, row[4:7])) == s["nodes"]
        raw = struct.unpack_from("<6d", data, 48 * (t * len(points) + i))
        assert list(map(float, row[7:13])) == [v * 1000 for v in raw]
        pairs = [(0, 1), (0, 2), (1, 2)]
        gaps = [
            math.dist(raw[2 * a : 2 * a + 2], raw[2 * b : 2 * b + 2]) for a, b in pairs
        ]
        pair = tuple(info["depths"].index(float(v)) for v in row[13:15])
        assert pair in pairs
        gap = max(gaps)
        assert math.isclose(gaps[pairs.index(pair)], gap, rel_tol=1e-14)
        assert math.isclose(float(row[15]), gap * 1000, rel_tol=1e-14)
        assert math.isclose(float(row[16]), gap / info["max_m"], rel_tol=1e-14)
        assert row[17] == step["source"]


def inspect_slope(home, folder, width):
    catalog = slope_catalog(folder)
    info, points, _ = catalog
    fine = fine_files(folder)
    if "full-results.html" in fine:
        if not home.locator("#independent").is_visible():
            home.locator("#limits > summary").click()
        with home.expect_popup() as direct:
            home.locator("#independent").click()
        summary = direct.value
        summary.set_viewport_size({"width": width, "height": 880})
        summary.wait_for_selector("#count")
        assert summary.url == (folder / "slope/full-results.html").as_uri()
        assert "3 / 3" in summary.inner_text("#count")
        assert summary.locator("svg title").count() == 661
        assert "117.270117 µm" in summary.inner_text("figcaption")
        assert not summary.evaluate("document.documentElement.scrollWidth>innerWidth")
        assert [
            cell.inner_text()
            for cell in summary.locator("tbody tr td:nth-child(4)").all()
        ] == ["2.4170%", "5.9622%", "0.9426%"]
        assert summary.locator("nav a").count() == 2
        for target, selector in (
            ("full-view.html", "#value"),
            ("error-change.html", "#delta"),
        ):
            summary.locator(f'nav a[href="{target}"]').click()
            summary.wait_for_selector(selector + ":not(:empty)")
            assert summary.url == (folder / "slope" / target).as_uri()
            summary.go_back()
        summary.close()
    with home.expect_popup() as popup:
        home.locator("#slope").click()
    page = popup.value
    page.set_viewport_size({"width": width, "height": 880})
    page.wait_for_selector("#point:not(:empty)")
    assert page.url == (folder / "slope/index.html").as_uri()
    assert (
        page.inner_text("#score") == "2.003%" and page.inner_text("#spread") == "1.754%"
    )
    assert page.locator("#check").get_attribute("class") == "pass"
    assert page.locator("#criterion").get_attribute("class") == "fail"
    assert (
        page.inner_text("#point") == "参照節点 102"
        and page.inner_text("#distance") == "0.21819"
    )
    assert page.locator("#curve circle").count() == 29
    assert not page.evaluate("document.documentElement.scrollWidth>innerWidth")

    def exported(button):
        with page.expect_download() as dl:
            page.locator(button).click()
        with dl.value.path().open(encoding="ascii", newline="") as f:
            return list(csv.reader(f))

    check_depth_csv(exported("#allCsv"), catalog, [(28, i) for i in range(len(points))])
    page.locator("#picks button").nth(1).click()
    k = next(i for i, p in enumerate(points) if p["x"] == 30.6125 and p["z"] == 0.5)
    assert page.inner_text("#ratio") == "1.045%"
    page.locator("#zoom").click()
    assert page.locator("#zoom").get_attribute("aria-pressed") == "true"
    page.locator("#first").click()
    assert page.inner_text("#distance") == "0.09793"
    assert page.locator("#prev").is_disabled()
    check_depth_csv(exported("#traceCsv"), catalog, [(t, k) for t in range(29)])
    page.locator("#next").click()
    assert page.locator("#at").input_value() == "4069"
    page.locator("#at").press("ArrowLeft")
    assert page.locator("#at").input_value() == "4068"
    for row in info["steps"]:
        page.locator("#at").fill(str(row["step"]))
        assert f"{row['above']} / 3,321" in page.inner_text("#count")
        assert page.inner_text("#spread") == "1.754%"
    page.locator("#plot").press("ArrowRight")
    assert "31 m" in page.inner_text("#loc")
    page.locator("#scope").select_option("ref")
    page.locator("#peak").click()
    assert "1 / 661" in page.inner_text("#count")
    assert page.inner_text("#point") == "参照節点 102"
    check_depth_csv(
        exported("#allCsv"),
        catalog,
        [(28, i) for i, p in enumerate(points) if p["ref"]],
    )
    page.locator("#first").click()
    assert page.inner_text("#distance") == "0.16401"
    page.locator("#last").click()
    assert page.locator("#next").is_disabled()
    assert page.inner_text("#ratio") == "1.754%"
    assert not page.evaluate("document.documentElement.scrollWidth>innerWidth")
    reports = [
        ("held-nodes.html", "#score"),
        ("accepted-gravity/index.html", "#step"),
        ("equilibrium.html", "#summary"),
    ]
    if fine:
        reports.extend(
            [("fine-section.html", "#mref"), ("fine-compare.html", "#point")]
        )
    if "full-results.html" in fine:
        reports.extend(
            [
                ("full-results.html", "#count"),
                ("full-view.html", "#value"),
                ("error-change.html", "#delta"),
            ]
        )
    if "depth-variance.html" in fine:
        reports.append(("depth-variance.html", "#coords"))
    for name, selector in reports:
        with page.expect_popup() as report:
            page.locator(f'nav a[href="{name}"]').click()
        child = report.value
        child.set_viewport_size({"width": width, "height": 880})
        child.wait_for_selector(selector + ":not(:empty)")
        fragment = "#159/sign/all" if name == "depth-variance.html" else ""
        assert child.url == (folder / "slope" / name).as_uri() + fragment, child.url
        if name == "fine-section.html":
            stages = child.locator("#stages button")
            assert stages.count() == 9
            stages.last.click()
            assert child.inner_text("#mref").startswith("117.300")
        elif name == "fine-compare.html":
            child.click("#peak")
            assert child.input_value("#pick") == "157"
            child.click("#next")
            assert child.input_value("#pick") == "158"
        elif name == "full-results.html":
            assert "3 / 3" in child.inner_text("#count")
        elif name == "full-view.html":
            assert child.locator("#stage option").count() == 9
            assert "全重力と保持を確認" in child.inner_text("#result")
            child.select_option("#stage", "0")
            assert "未判定" in child.inner_text("#result")
        elif name == "error-change.html":
            assert child.input_value("#pair") == "one-full"
            assert child.locator("#pair option").count() == 3
        elif name == "depth-variance.html":
            check_trial_sheet.variance(child)
        if name in pack.trial_slope.FULL_REPORTS:
            assert not child.evaluate("document.documentElement.scrollWidth>innerWidth")
        child.close()
    page.locator("header a").click()
    page.wait_for_selector("#samples button")
    assert page.url == home.url
    page.close()
    print(
        width,
        "verified 29 slope snapshots, three depth pairs and CSV exports",
        flush=True,
    )


def inspect_chain(page, last):
    assert page.locator("#grid button").count() == 25
    with page.expect_download() as saved:
        page.click("#save")
    with saved.value.path().open(encoding="ascii", newline="") as stream:
        rows = list(csv.DictReader(stream))
    assert len(rows) == 2 * (last - 829)
    if last >= 847:
        with page.expect_download() as parts:
            page.click("#partsCsv")
        with parts.value.path().open(encoding="ascii", newline="") as stream:
            details = list(csv.DictReader(stream))
        assert len(details) == len(rows)
        assert page.locator("#budgetBars button").count() == last - 829
        for a, b in zip(rows, details, strict=True):
            assert (a["step"], a["side"]) == (b["step"], b["side"])
            total = sum(
                int(b[k + "_hi_1e-18"]) for k in ("center", "quadrature", "history")
            )
            assert total == int(a["corrected_hi_1e-18"]) == int(b["total_hi_1e-18"])
            if a["step"] in ("841", "846"):
                assert int(b["first_lo_1e-18"]) < 10**8 < int(b["first_hi_1e-18"])
            else:
                assert not b["first_lo_1e-18"] and not b["first_hi_1e-18"]
            if last >= 851:
                depths = [b[k + "_hi_1e-18"] for k in ("depth4", "depth5")]
                assert all(
                    b[k + "_hi_1e-18"] == "" for k in ("sum", "patch_mixed", "mixed")
                )
                if int(a["step"]) >= 850:
                    assert (
                        int(b["patch_quadrature_hi_1e-18"])
                        > int(depths[0])
                        > int(depths[1])
                    )
                    assert depths[1] == b["quadrature_hi_1e-18"]
                else:
                    assert depths == ["", ""]
            if last >= 849 and int(a["step"]) < 850:
                assert b["patch_quadrature_hi_1e-18"] == (
                    "38729099" if a["step"] == "849" else ""
                )
            if int(a["step"]) >= 847:
                assert int(b["previous_quadrature_hi_1e-18"]) > int(
                    b["quadrature_hi_1e-18"]
                )
    assert {(x["side"], int(x["step"])) for x in rows} == {
        (side, step) for side in ("plus", "minus") for step in range(830, last + 1)
    }
    for r in rows:
        assert int(r["saved_lo_1e-18"]) > 10**8 > int(r["corrected_hi_1e-18"])
        page.select_option("#side", r["side"])
        page.locator("#steps button", has_text=r["step"]).click()
        assert r["step"] in page.inner_text("#heading")
        if last >= 843:
            revised = r["step"] in ("841", "846")
            assert page.locator("#closeup i").count() == (2 if revised else 1)
            assert ("判定保留" in page.inner_text("#passNote")) == revised
            if revised:
                assert ("1.663" if r["step"] == "841" else "1.065") in page.inner_text(
                    "#closeup"
                )
                assert "0.874" in page.inner_text("#closeup")
        if last >= 847:
            b = next(
                x for x in details if x["side"] == r["side"] and x["step"] == r["step"]
            )
            assert (
                page.locator("#budgetBars [aria-pressed=true]").get_attribute(
                    "data-step"
                )
                == r["step"]
            )
            for key, field in zip(
                ("termC", "termQ", "termH"),
                ("center", "quadrature", "history"),
                strict=True,
            ):
                assert (
                    page.inner_text("#" + key)
                    == f"{int(b[field + '_hi_1e-18']) / 1e8:.8f} 倍"
                )
            assert page.is_visible("#previousBound") == (int(r["step"]) >= 847)
            if last >= 849:
                assert page.is_visible("#projectionNote") == (int(r["step"]) >= 849)
            if last >= 851:
                assert page.is_visible("#boundsBox") == (int(r["step"]) >= 850)
                assert not page.is_visible("#mixNote")
                if int(r["step"]) >= 850:
                    values = [
                        f"{int(b[k + '_hi_1e-18']) / 1e8:.8f} 倍"
                        for k in (
                            "previous_quadrature",
                            "patch_quadrature",
                            "depth4",
                            "depth5",
                        )
                    ]
                    assert page.locator("#limitRows b").all_inner_texts() == values
                    assert page.inner_text("#limitRows .used b") == page.inner_text(
                        "#termQ"
                    )
                    assert not page.evaluate(
                        "document.documentElement.scrollWidth>innerWidth"
                    )
        assert page.locator(".force b.ok").count() == 1
        assert page.locator(".force b.bad").count() == (1 if r["step"] == "830" else 2)
        page.click("#peak")
        assert page.locator("#grid [aria-pressed=true]").count() == 1
        with page.expect_download() as saved:
            page.click("#vectors")
        with saved.value.path().open(encoding="ascii", newline="") as stream:
            nodes = list(csv.DictReader(stream))
        assert len(nodes) == len({n["node"] for n in nodes}) == 200
        assert all(n["side"] == r["side"] and n["step"] == r["step"] for n in nodes)
        peak = max(abs(int(n["d" + a + "_am"])) for a in "xyz" for n in nodes)
        assert f"{peak / 1e6:.6f}" in page.inner_text("#point")
    if last >= 851:
        page.click("#depthStart")
        assert "850" in page.inner_text("#heading")
        page.click("#depthLatest")
        assert str(last) in page.inner_text("#heading")
    if last >= 847:
        page.click("#firstRefine")
        assert "841" in page.inner_text("#heading")
        page.click("#secondRefine")
        assert "846" in page.inner_text("#heading")
        page.click("#flip")
        assert "正側" in page.inner_text("#heading")
        page.click("#worst")
        highest = max(
            (x for x in rows if x["side"] == "plus"),
            key=lambda x: int(x["corrected_hi_1e-18"]),
        )
        assert highest["step"] in page.inner_text("#heading")
        page.locator('#budgetBars [data-step="847"]').click()
        page.click("#toDetail")
        assert "step=847" in page.url and "847" in page.inner_text("#heading")
        assert not page.evaluate("document.documentElement.scrollWidth>innerWidth")
    page.select_option("#slice", "3")
    page.select_option("#axis", "Z")
    page.locator("#grid button").first.click()
    a = page.inner_text("#point")
    page.select_option("#slice", "4")
    b = page.inner_text("#point")
    assert a != b and "(0, 1, 0.5)" in a and "(0, 1, 0.5)" in b
    bookmark = page.url
    page.reload()
    assert page.url == bookmark and page.inner_text("#point") == b
    page.locator("summary").click()
    assert page.locator("#onset tr").count() == 4


def inspect_contact(home, folder, width):
    with home.expect_popup() as popup:
        home.locator("#contact").click()
    menu = popup.value
    menu.set_viewport_size({"width": width, "height": 880})
    menu.wait_for_selector("a.card")
    assert menu.url == (folder / "contact/index.html").as_uri()
    links = menu.locator("a.card")
    reports = [key for key in contact_files(folder) if key != "index.html"]
    assert links.count() == len(reports)
    for link, report in zip(links.all(), reports, strict=True):
        assert link.get_attribute("href") == report
        with menu.expect_popup() as detail:
            link.click()
        page = detail.value
        page.set_viewport_size({"width": width, "height": 880})
        page.wait_for_load_state("load")
        target = (folder / "contact" / report).as_uri()
        last = {
            "c02/chain-view.html": 834,
            "c02/chain-range.html": 840,
            "c02/chain-resumed.html": 843,
            "c02/chain-detail.html": 847,
            "c02/chain-gram.html": 849,
            "c02/chain-depth.html": 851,
        }.get(report)
        if last:
            target += f"#side=plus&step={last}&axis=0&node=100"
        assert page.url == target
        if report == "c01/partial-factors.html":
            page.select_option("#field", "plastic_dissipation")
            assert "+12.02%" in page.inner_text("#bars")
            page.select_option("#stage", "common")
            assert "-6.94%" in page.inner_text("#bars")
            with page.expect_download() as pending:
                page.locator("#csv").click()
            with pending.value.path().open(encoding="utf8", newline="") as stream:
                assert len(list(csv.DictReader(stream))) == 704
        elif report == "c01/partial-view.html":
            page.locator("#peak").click()
            assert page.locator("#phase").input_value() == "0"
            assert page.locator("#sample").input_value() == "47"
            page.select_option("#mode", "0")
            assert page.locator("#sample").input_value() == "52"
        elif report == "c01/opening-matrix.html":
            page.select_option("#field", "plastic_dissipation")
            assert page.locator("#field option").count() == 22
            assert page.locator("#stage option").count() == 8
        elif report == "c01/recontact-points.html":
            page.select_option("#stage", "return")
            page.select_option("#metric", "negative")
            points = page.locator(".grid button")
            assert points.count() == 96
            points.last.click()
            assert page.inner_text("#selected").endswith("32")
        elif report in (
            "c01/closed-loading.html",
            "c01/recontact-bridge.html",
            "c01/shear-floor.html",
        ):
            count = {
                "c01/closed-loading.html": 6,
                "c01/recontact-bridge.html": 10,
                "c01/shear-floor.html": 12,
            }[report]
            assert page.locator("#scores tbody tr").count() == count
            if count == 12:
                for mode in ("shear8", "shear12"):
                    page.click(f"[data-mode={mode}]")
                    assert "初期せん断の下限" in page.inner_text("#name")
                    assert "5 / 8" in page.inner_text("#row-" + mode)
                    assert page.inner_text("#decision") == "改善条件未達"
            if count >= 10:
                page.click("[data-mode=restored]")
                assert "7 / 8" in page.inner_text("#row-restored")
                assert "154 / 154" in page.inner_text("#row-restored")
                for mode in ("bridge12", "bridge14"):
                    page.click(f"[data-mode={mode}]")
                    assert "再接触の下限" in page.inner_text("#name")
            page.click("[data-mode=weighted]")
            assert "138 / 154" in page.inner_text("#row-weighted")
            assert page.inner_text("#decision") == "改善条件未達"
            page.click("#issues [data-field=reaction][data-stage=shear]")
            assert "細かい側の差が縮小せず" in page.inner_text("#checks")
        elif report == "c02/probe-view.html":
            page.locator('[data-at="909"]').click()
            assert page.locator("#map .mixed").get_attribute("data-id") == "58"
            page.locator("#next").click()
            assert page.locator("#map .mixed").count() == 0
            assert page.locator("#time").input_value() == "910"
        elif report == "c02/shear.html":
            assert page.input_value("#step") == "922"
            page.select_option("#side", "minus")
            assert page.input_value("#step") == "920"
        elif report == "c02/reclosure.html":
            assert page.input_value("#step") == "2595"
            assert page.inner_text("#gain") == "306 件"
            page.select_option("#side", "minus")
            assert page.input_value("#step") == "2537"
            assert page.inner_text("#gain") == "437 件"
            assert page.inner_text("#pending") == "787 件"
        elif report == "c02/reversal.html":
            assert page.inner_text("#passed") == "3,154 件"
            page.select_option("#side", "minus")
            assert page.inner_text("#passed") == "3,145 件"
            page.click("#example")
            assert page.input_value("#step") == "3200"
        elif report == "c02/face-balance.html":
            assert "未達 821 件" in page.inner_text('[data-rule="p8"]')
            page.select_option("#side", "minus")
            assert "未達 820 件" in page.inner_text('[data-rule="p8"]')
            page.select_option("#stage", "shear")
            assert "317 / 317" in page.inner_text('[data-rule="6"] .summary')
            page.click('[data-window="open_1"]')
            assert page.locator("article.pass").count() == 4
            assert "953 / 953" in page.inner_text('[data-rule="p8"] .summary')
            with page.expect_download() as pending:
                page.click("#save")
            with pending.value.path().open(encoding="ascii", newline="") as stream:
                rows = list(csv.DictReader(stream))
                assert len(rows) == 72
                assert (
                    sum(int(r["tested"]) for r in rows if r["stage"] == "all")
                    == 1874 * 8
                )
        elif last:
            inspect_chain(page, last)
        elif report == "c02/history-rules.html":
            assert page.input_value("#step") == "832"
            assert page.inner_text("#vP8 em") == "基準超過"
            for key in ("d4", "d5"):
                assert page.inner_text("#v" + key + " em") == "基準以内"
                assert "3,327 / 3,327" in page.inner_text("#c" + key + " strong")
            page.select_option("#side", "minus")
            page.click("#cd5 button")
            assert page.input_value("#step") == "1047"
            page.select_option("#stage", "5")
            assert "572 / 572" in page.inner_text("#cd5 strong")
            with page.expect_download() as pending:
                page.click("#csv")
            with pending.value.path().open(encoding="ascii", newline="") as stream:
                exported = list(csv.DictReader(stream))
                assert len(exported) == 39924
                assert sum(r["status"] == "exceeds" for r in exported) == 32
                assert all(
                    r["status"] == "within" for r in exported if r["rule"] != "P8"
                )
        elif report == "c02/onset.html":
            assert page.input_value("#step") == "832"
            assert page.inner_text("#bad") == "7 件"
            page.select_option("#side", "minus")
            assert page.inner_text("#bad") == "10 件"
            page.locator("#steps button", has_text="842").click()
            assert page.inner_text("#low") == "0.1011428%"
            assert page.inner_text("#status") == "基準超過"
            page.select_option("#mode", "signed")
            assert page.inner_text("#bad") == "8 件"
            assert page.inner_text("#high") == "0.0963660%"
            assert page.inner_text("#status") == "基準以内"
            with page.expect_download() as pending:
                page.click("#csv")
            with pending.value.path().open(encoding="ascii", newline="") as stream:
                intervals = list(csv.DictReader(stream))
                assert len(intervals) == 368
                assert sum(r["status"] == "exceeds" for r in intervals) == 32
                assert all(r["status"] != "unknown" for r in intervals)
        elif report == "c02/reload-quarter.html":
            for side, peak, first in (
                ("plus", "3486", "3437"),
                ("minus", "3392", "3428"),
            ):
                page.select_option("#side", side)
                assert "572 件中 572 件" in page.inner_text("#report")
                assert page.input_value("#step") == peak
                page.click("#gain")
                assert page.input_value("#scope") == "zoom"
                assert page.input_value("#step") == first
                assert "新たに" in page.inner_text("#status")
                page.click("#jump")
                assert page.input_value("#scope") == "all"
                assert page.input_value("#step") == peak
            with page.expect_download() as pending:
                page.click("#csv")
            with pending.value.path().open(encoding="ascii", newline="") as stream:
                rows = list(csv.DictReader(stream))
                assert len(rows) == 1144
                assert all(0 < int(r["field_ppb"]) <= 1000000 for r in rows)
            if "c02/onset.html" in reports:
                page.click('a[href="onset.html"]')
                page.wait_for_selector("#steps button")
                assert page.url == (folder / "contact/c02/onset.html").as_uri()
                assert page.inner_text("#bad") == "7 件"
        elif report in ("c02/reload.html", "c02/reload-local.html"):
            local = report == "c02/reload-local.html"
            starts = ("3437", "3428") if local else ("3413", "3404")
            for side, first in zip(("plus", "minus"), starts, strict=True):
                page.select_option("#side", side)
                page.click("#jump")
                assert page.input_value("#step") == first
                assert page.inner_text("#status") == "保留"
                page.click("#jump")
                assert page.input_value("#step") == ("3464" if local else "3472")
        elif report == "c02/history.html":
            page.select_option("#range", "anchors")
            assert "448" in page.inner_text("#count")
            assert page.locator('a[href="index.html"]').count() == 1
        elif report == "c02/index.html":
            page.select_option("#period", "1050")
            page.locator("#max").click()
            assert page.locator("#point").input_value()
        else:
            raise AssertionError("unverified contact comparison: " + report)
        assert page.evaluate("document.documentElement.scrollWidth<=innerWidth"), (
            report,
            width,
        )
        page.close()
    assert menu.evaluate("document.documentElement.scrollWidth<=innerWidth")
    menu.locator('a[href="../index.html"]').click()
    menu.wait_for_selector("#samples button")
    assert menu.url == home.url
    menu.close()
    print(width, "contact reports and return to five samples OK", flush=True)


def inspect_tour(page, folder, width):
    """Walk the 29 stages, crossing all four example boundaries in both directions."""
    home = (folder / "index.html").read_text(encoding="utf8")
    (payload,) = re.findall(r"^const samples=(.+);$", home, re.MULTILINE)
    samples = json.loads(payload)
    tour = []
    for s in samples:
        path = folder / s["id"] / "stage-summary.csv"
        with path.open(encoding="utf8", newline="") as stream:
            for frame, row in zip(s["frames"], csv.DictReader(stream), strict=True):
                tour.append((s, frame, row))
    assert len(tour) == 29
    page.locator("#overview summary").click()
    table = page.locator("#overview tbody button")
    assert table.count() == len(tour)
    with page.expect_download() as saved:
        page.locator("#allCsv").click()
    assert saved.value.suggested_filename == "SolidCraft-29-stages.csv"
    raw = saved.value.path().read_bytes()
    assert raw == pack.all_stages_csv(samples)
    rows = list(csv.DictReader(io.StringIO(raw.decode("utf-8-sig"), newline="")))
    for index, ((s, f, src), row) in enumerate(zip(tour, rows, strict=True)):
        assert row["position"] == str(index + 1) and row["sample"] == s["id"]
        assert row["sample_title"] == s["title"] and row["stage"] == f["name"]
        assert all(row[k] == src.get(k, "") for k in list(row)[4:])
    assert page.evaluate("document.documentElement.scrollWidth<=innerWidth")
    page.click("#firstStage")
    for pos, (s, f, _) in enumerate(tour):
        if pos:
            page.click("#nextStage")
        j = f["frame_index"]
        assert page.url.endswith(f"#stage/{s['id']}/{j}")
        assert (
            page.inner_text("#title") == s["title"]
            and page.inner_text("#key") == f["name"]
        )
        assert (
            page.locator("#report").get_attribute("href")
            == f"{s['id']}/report.html?step={j}"
        )
        if (folder / "retries.html").is_file():
            assert (
                page.get_attribute("#retryLink", "href")
                == f"retries.html#{s['id']}/{j}/0/all"
            )
        assert table.nth(pos).get_attribute("aria-current") == "step"
        assert page.locator("#prevStage").is_disabled() == (pos == 0)
        assert page.locator("#nextStage").is_disabled() == (pos == len(tour) - 1)
        assert page.evaluate("document.documentElement.scrollWidth<=innerWidth")
    page.reload()
    assert page.inner_text("#key") == "hydrostatic_reset"
    for pos in (20, 13, 6, 3):
        if page.locator("#overview").get_attribute("open") is None:
            page.click("#overview summary")
        table.nth(pos).click()
        assert page.inner_text("#key") == "initial_equilibrated"
        assert page.locator("#graph button").first.evaluate(
            "(el)=>el===document.activeElement"
        )
        page.click("#prevStage")
        assert table.nth(pos - 1).get_attribute("aria-current") == "step"
    page.goto((folder / "index.html").as_uri() + "#stage/WetRefined/2")
    page.locator("#key").filter(has_text="open").wait_for()
    assert page.inner_text("#title") == pack.SAMPLES["WetRefined"][0]
    page.goto((folder / "index.html").as_uri() + "#stage/WetCycle/99")
    page.locator("#code").filter(has_text="01 / Column").wait_for()
    page.goto((folder / "index.html").as_uri())
    print(
        width,
        "29-stage tour, CSV, direct links and cross-example navigation OK",
        flush=True,
    )


def inspect_home(context, folder, width):
    page = context.new_page()
    page.set_viewport_size({"width": width, "height": 880})
    page.goto((folder / "index.html").as_uri())
    assert page.locator("#samples button").count() == 5
    if page.locator("#guideStart").count():
        check_trial_guide.inspect(page, folder, width)
    if page.locator("#inputs").count():
        check_trial_inputs.inspect(page, folder, width)
    if page.locator("#movement").count():
        check_trial_movement.inspect(page, folder, width)
    if page.locator("#seamLink").count():
        check_trial_seam.inspect(page, folder, width)
    if page.locator("#sheetLink").count():
        check_trial_sheet.inspect(page, folder, width)
    if page.locator("#retryLink").count():
        check_trial_retries.inspect(page, folder, width)
    if page.locator("#eventLink").count():
        check_trial_events.inspect(page, folder, width)
    if page.locator("#attemptsLink").count():
        check_trial_attempts.inspect(page, folder, width)
    if page.locator("#volumeLink").count():
        check_trial_volume.inspect(page, folder, width)
    if page.locator("#strainLink").count():
        check_trial_strain.inspect(page, folder, width)
    if page.locator("#jointLink").count():
        check_trial_joint.inspect(page, folder, width)
    assert "29" in page.locator("#count").inner_text()
    if page.locator("#overview").count():
        inspect_tour(page, folder, width)
    if page.locator("#changes").count():
        check_trial_changes.inspect(page, folder, width)
    if (folder / "contact").is_dir():
        inspect_contact(page, folder, width)
        if page.locator("#fullReload").count():
            page.locator("#limits > summary").click()
            if (folder / "material.html").is_file():
                with page.expect_popup() as nc:
                    page.click("#material")
                comparison_page = nc.value
                comparison_page.set_viewport_size({"width": width, "height": 880})
                comparison_page.wait_for_load_state("load")
                assert comparison_page.url == (folder / "material.html").as_uri()
                assert comparison_page.inner_text("#leftCount") == "超過 59 点"
                comparison_page.select_option("#trial", "1998")
                comparison_page.click('[data-point="351"]')
                assert (
                    comparison_page.inner_text("#values tr:first-child td:last-child")
                    == "停止"
                )
                assert comparison_page.inner_text("#rightCount") == "超過 0 点"
                assert comparison_page.evaluate(
                    "document.documentElement.scrollWidth<=innerWidth"
                )
                comparison_page.close()
                tangent_available = (folder / "tangent.html").is_file()
                if tangent_available:
                    with page.expect_popup() as tangent:
                        page.click("#tangent")
                    detail = tangent.value
                    detail.set_viewport_size({"width": width, "height": 880})
                    detail.wait_for_load_state("load")
                    assert detail.url == (folder / "tangent.html").as_uri()
                    assert detail.locator("#matrix button").count() == 36
                    detail.select_option("#count", "256")
                    assert "3 / 6" in detail.inner_text("#summary")
                    detail.locator("#methods button").nth(4).click()
                    assert "未達" in detail.locator("#methods tr").nth(4).inner_text()
                    assert detail.evaluate(
                        "document.documentElement.scrollWidth<=innerWidth"
                    )
                    detail.close()
                with page.expect_popup() as closed:
                    page.click("#closedLoading")
                closed.value.wait_for_load_state("load")
                if (folder / "contact/c01/shear-floor.html").is_file():
                    name, count = "shear-floor.html", 12
                elif tangent_available:
                    name, count = "recontact-bridge.html", 10
                else:
                    name, count = "closed-loading.html", 6
                assert closed.value.url == (folder / "contact/c01" / name).as_uri()
                assert closed.value.locator("#scores tbody tr").count() == count
                closed.value.close()
            if (folder / "contact/c02/face-balance.html").is_file():
                with page.expect_popup() as face:
                    page.click("#faceBalance")
                face.value.wait_for_load_state("load")
                assert (
                    face.value.url
                    == (folder / "contact/c02/face-balance.html").as_uri()
                )
                assert "1,874 / 4,156" in face.value.inner_text("#coverage")
                face.value.close()
            with page.expect_popup() as direct:
                page.click("#fullReload")
            loaded = direct.value
            loaded.wait_for_load_state("load")
            assert loaded.url == (folder / "contact/c02/reload-quarter.html").as_uri()
            assert loaded.input_value("#step") == "3486"
            loaded.close()
            if page.locator("#historyRules").count():
                with page.expect_popup() as comparison:
                    page.click("#historyRules")
                detail = comparison.value
                detail.wait_for_load_state("load")
                assert (
                    detail.url == (folder / "contact/c02/history-rules.html").as_uri()
                )
                assert detail.inner_text("#vP8 em") == "基準超過"
                assert detail.inner_text("#vd5 em") == "基準以内"
                detail.close()
            if page.locator("#onset").count():
                with page.expect_popup() as early:
                    page.click("#onset")
                detail = early.value
                detail.wait_for_load_state("load")
                assert detail.url == (folder / "contact/c02/onset.html").as_uri()
                assert detail.inner_text("#status") == "基準超過"
                detail.close()
            page.locator("#limits > summary").click()
    if (folder / "slope").is_dir():
        inspect_slope(page, folder, width)
    page.locator("#how").click()
    assert page.locator("#rerun").get_attribute("open") is not None
    for i, sample in enumerate(pack.SAMPLES):
        page.locator("#samples button").nth(i).click()
        assert page.locator("#title").inner_text() == pack.SAMPLES[sample][0]
        if (folder / "pressure.html").exists():
            assert page.locator("#pressureLink").is_visible() == (i < 2)
            if i < 2:
                assert (
                    page.locator("#pressureLink").get_attribute("href")
                    == f"pressure.html#{sample}/4"
                )
        with (folder / sample / "stage-summary.csv").open(
            encoding="utf8", newline=""
        ) as stream:
            rows = list(csv.DictReader(stream))
        assert len(rows) == [3, 3, 7, 7, 9][i]
        assert page.locator("#graph button").count() == len(rows)
        for j, row in enumerate(rows):
            page.locator("#graph button").nth(j).click()
            current = float(page.locator("#values b").first.inner_text())
            assert abs(current - float(row["max_total_norm_mm"])) <= 0.0000051
            assert (
                page.locator("#report").get_attribute("href")
                == f"{sample}/report.html?step={j}"
            )
            assert page.evaluate("document.documentElement.scrollWidth <= innerWidth")
        inspect_pair(page, folder, sample, contact_rows(folder))
        if width > 800:
            for key in ("mesh", "ground", "stages", "csv"):
                name = "stage-summary.csv" if key == "csv" else key + ".json"
                with page.expect_download() as download:
                    page.locator("#" + key).click()
                assert (
                    download.value.path().read_bytes()
                    == (folder / sample / name).read_bytes()
                )
        with context.expect_page() as event:
            page.locator("#report").click()
        report = event.value
        report.set_viewport_size({"width": width, "height": 880})
        report.wait_for_selector("#step")
        assert int(report.locator("#step").input_value()) == len(rows) - 1
        assert report.locator("#stages tbody tr").count() == len(rows)
        buttons = report.locator("nav button")
        assert buttons.count() == (4 if i < 2 else 5)
        for tab in range(1, buttons.count()):
            buttons.nth(tab).click()
            report.wait_for_selector('iframe[data-ready="true"]:visible')
            child = report.frame_locator("iframe:visible")
            child.locator("body").wait_for()
            assert len(child.locator("body").inner_text()) > 10
        report.close()
        print(width, sample, "OK", flush=True)
    page.close()


def check_pressure_report(folder, key, tick, row, top):
    name = "report.html" if tick == 4 else f"load-{tick / 4:.2f}.html"
    assert row["report"] == f"{key}/{name}"
    contents = (folder / row["report"]).read_text(encoding="utf8")
    assert f"<h1>{key} · {tick / 4:.2f} kPa</h1>" in contents
    (raw,) = re.findall(
        r'<script id="report" type="application/json">(.+?)</script>', contents
    )
    model = json.loads(raw)
    assert tuple(f["name"] for f in model["frames"]) == pack.trial_pressure.NAMES
    tab = "修正 Cam Clay" if key == "MccColumn" else "応力経路"
    assert [p["label"] for p in model["pages"]] == ["断面図", tab, "試行履歴"]
    # Check the displayed response, not just the file name or the new heading.
    section, stress, history = [
        json.loads(
            p["html"].split("<script ", 1)[1].split(">", 1)[1].split("</script>", 1)[0]
        )
        for p in model["pages"]
    ]
    assert section["source"] == stress["source"] == history["sha256"] == model["result"]
    assert len(top) == 4
    if "profile_mm" in row:
        assert len(row["profile_mm"]) == 2
        for frame, values in zip(section["frames"][1:], row["profile_mm"], strict=True):
            assert len(values) == len(frame["u"]) == 12
            assert all(
                math.isclose(-u[2], v, abs_tol=1e-12, rel_tol=1e-12)
                for u, v in zip(frame["u"], values, strict=True)
            )
    expected = [0, row["loaded_mm"], row["remaining_mm"]]
    for frame, value in zip(section["frames"], expected, strict=True):
        mean = -math.fsum(frame["u"][node][2] for node in top) / len(top)
        assert math.isclose(mean, value, abs_tol=1e-12, rel_tol=1e-12)


def pressure_catalog(folder):
    html = (folder / "pressure.html").read_text(encoding="utf8")
    (data,) = re.findall(r"^const catalog=(.+);$", html, re.MULTILINE)
    catalog = json.loads(data)
    cases = catalog["cases"]
    assert tuple(cases) == pack.trial_pressure.COLUMNS
    table = base64.b64decode(catalog["csv"], validate=True)
    assert table == pack.trial_pressure.table(cases)
    assert len(list(csv.DictReader(io.StringIO(table.decode())))) == 40
    for key, rows in cases.items():
        template = (folder / key / "stages.json").read_bytes()
        top = json.loads((folder / key / "mesh.json").read_bytes())["node_sets"]["top"]
        assert len(rows) == 20
        for i, row in enumerate(rows, 1):
            if 'id="profiles"' in html:
                assert "profile_mm" in row
            assert row["pressure_kpa"] == i / 4
            assert base64.b64decode(
                row["deck"], validate=True
            ) == pack.trial_pressure.deck(template, i)
            assert 0 <= row["maximum_force_ratio"] <= 1e-8
            assert row["loaded_mm"] - row["remaining_mm"] == row["rebound_mm"]
            if "report" in row:
                check_pressure_report(folder, key, i, row, top)
    return cases


def rerun_pressure(folder, output):
    exe = folder / pack.LAUNCHER
    for tag, pressure in (
        ("Column", "1.001"),
        ("Column", "0"),
        ("Column", "-0.5"),
        ("MccColumn", "5.25"),
        ("MccColumn", "1.1"),
        ("WetCycle", "1"),
    ):
        dest = output / "invalid"
        failed = subprocess.run(
            [exe, "--verify-pressure", tag, pressure, dest],
            capture_output=True,
            check=False,
        )
        assert failed.returncode != 0 and not dest.exists()
    for key, rows in pressure_catalog(folder).items():
        for i, row in enumerate(rows, 1):
            dest = output / f"{key}-{i}"
            cmd = [exe, "--verify-pressure", key, str(i / 4), dest]
            subprocess.run(cmd, check=True)
            result = (dest / "stage-results.json").read_bytes()
            stage_input = (dest / "stages.json").read_bytes()
            assert stage_input == base64.b64decode(row["deck"])
            assert pack.fingerprint(result) == row["fingerprint"]
            data = json.loads(result)
            assert data["complete"] is True
            if "profile_mm" in row:
                mesh = json.loads((folder / key / "mesh.json").read_bytes())
                assert (
                    pack.trial_pressure.settlement_profile(data, mesh)
                    == row["profile_mm"]
                )
            frames = data["frames"]
            assert [f["state"]["surface_pressure_kpa"] for f in frames] == [0, i / 4, 0]
            log = (dest / "run.txt").read_text(encoding="utf-8-sig")
            assert f"{key}  MATCH" in log and f"Pressure  {i / 4:.2f} kPa" in log
            for field, frame in zip(
                ("loaded_mm", "remaining_mm"), frames[1:], strict=True
            ):
                value = -1000 * frame["monitors"]["surface"]["mean_displacement_z_m"]
                assert math.isclose(row[field], value, rel_tol=1e-12)
                assert f"{row[field]:.5f} mm" in log
            if i == 4:
                assert (
                    pack.fingerprint((output / key / "stage-results.json").read_bytes())
                    == row["fingerprint"]
                )
                assert (
                    subprocess.run(cmd, check=False, capture_output=True).returncode
                    != 0
                )
                assert (dest / "stage-results.json").read_bytes() == result
                assert (dest / "stages.json").read_bytes() == stage_input
        print(key, "matched all 20 pressures", flush=True)


def inspect_pressure(context, folder, width, output):
    page = context.new_page()
    page.set_viewport_size({"width": width, "height": 900})
    catalog = pressure_catalog(folder)
    page.goto((folder / "pressure.html").as_uri() + "#MccColumn/9")
    assert page.locator("#pressure").input_value() == "9"
    assert "MccColumn" in page.locator("#caseId").inner_text()
    for key, rows in catalog.items():
        page.locator("#" + key).click()
        for i, row in enumerate(rows, 1):
            page.locator("#pressure").fill(str(i))
            assert page.locator("#pressureText").inner_text() == f"{i / 4:.2f}"
            for field in ("loaded", "remaining", "rebound"):
                actual = float(page.locator("#" + field).inner_text())
                assert abs(actual - row[field + "_mm"]) <= 0.0000051
            if "report" in row:
                detail = page.locator("#detail")
                assert detail.get_attribute("href") == row["report"] + "?step=1"
                assert detail.inner_text().startswith(f"{i / 4:.2f} kPa")
                if width > 800 or i in (1, 4, 10, 20):
                    with page.expect_popup() as event:
                        detail.click()
                    report = event.value
                    report.wait_for_selector("#step")
                    # The browser tab follows the current view (e.g. 断面図).
                    assert (
                        report.locator("h1").inner_text() == f"{key} · {i / 4:.2f} kPa"
                    )
                    assert report.locator("#step").input_value() == "1"
                    assert report.locator("#stages tbody tr").count() == 3
                    report.locator("nav button").last.click()
                    report.wait_for_selector('iframe[data-ready="true"]:visible')
                    report.close()
            else:
                assert (
                    page.locator("#standard").get_attribute("href")
                    == key + "/report.html?step=1"
                )
            assert (
                page.locator("#deck").get_attribute("href").split(",")[1] == row["deck"]
            )
            assert page.evaluate("document.documentElement.scrollWidth<=innerWidth")
        assert page.locator("#more").is_disabled()
        page.locator("#less").click()
        assert page.locator("#pressure").input_value() == "19"
        page.locator("#reset").click()
        assert page.locator("#pressure").input_value() == "4"
        box = page.locator("#plot").bounding_box()
        page.locator("#plot").click(
            position={"x": 36 + (box["width"] - 52) / 2, "y": 80}
        )
        assert page.locator("#pressure").input_value() == "10"
        with page.expect_download() as deck:
            page.locator("#deck").click()
        assert deck.value.path().read_bytes() == base64.b64decode(rows[9]["deck"])
    with page.expect_download() as table:
        page.locator("#csv").click()
    assert table.value.path().read_bytes() == pack.trial_pressure.table(catalog)

    def submit(raw, state):
        page.locator("#file").set_input_files(
            {
                "name": "stage-results.json",
                "mimeType": "application/json",
                "buffer": raw,
            }
        )
        page.wait_for_selector(f'#match[data-state="{state}"]')

    if output:
        for key, i in (("Column", 1), ("MccColumn", 20)):
            raw = (output / f"{key}-{i}" / "stage-results.json").read_bytes()
            submit(raw, "match")
            assert key in page.locator("#match").inner_text()
            assert int(page.locator("#pressure").input_value()) == i
            altered = raw.replace(
                b'"relative_force_residual": ',
                b'"relative_force_residual": 0.0,"changed": ',
                1,
            )
            submit(altered, "error")
            assert int(page.locator("#pressure").input_value()) == i
            timed = re.sub(rb'("elapsed_seconds": )[0-9.e+\-]+', rb"\g<1>2.25", raw)
            assert timed != raw
            submit(timed, "match")
            page.locator("#reset").click()
            assert page.locator("#match").get_attribute("data-state") == "idle"
    submit(b"{", "error")
    submit(b" " * 2097153, "error")
    assert "大きすぎ" in page.locator("#match").inner_text()
    if page.locator("#profiles").count():
        check_trial_profile.inspect(page, catalog, width)
    page.close()
    print(width, "40 pressures, downloads and local file checks OK", flush=True)


def offline(folder, edge, output=None):
    from playwright.sync_api import sync_playwright

    problems = []
    with sync_playwright() as driver:
        browser = driver.chromium.launch(executable_path=edge, headless=True)
        context = browser.new_context(offline=True)
        context.set_default_timeout(10000)
        context.on(
            "page", lambda page: page.on("pageerror", lambda e: problems.append(str(e)))
        )
        context.on(
            "request",
            lambda req: (
                problems.append(req.url)
                if req.url.startswith(("http:", "https:"))
                else None
            ),
        )
        beta = has_result_reader((folder / "index.html").read_text(encoding="utf8"))
        for width in (1280, 375):
            if beta:
                check_trial_beta.inspect(context, folder, width, output)
            if (folder / "validation.html").is_file():
                check_trial_validation.inspect(context, folder, width)
            inspect_home(context, folder, width)
            if (folder / "pressure.html").is_file():
                inspect_pressure(context, folder, width, output)
        browser.close()
    assert not problems, problems


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("folder", type=Path)
    mode = cli.add_mutually_exclusive_group()
    mode.add_argument("--rerun", type=Path, metavar="NEW_FOLDER")
    mode.add_argument("--batch", type=Path, metavar="NEW_FOLDER")
    mode.add_argument("--saved", type=Path, metavar="EXISTING_REPLAY")
    cli.add_argument("--edge", type=Path, metavar="MSEDGE_EXE")
    args = cli.parse_args()
    if not __debug__:
        cli.error("enable assertions")
    folder = args.folder.resolve()
    check_files(folder)
    changed_inputs(folder)
    if args.batch:
        check_trial_beta.batch(folder, args.batch.resolve())
    if args.rerun:
        args.rerun.mkdir()
        rerun(folder, args.rerun.resolve())
        if (folder / "pressure.html").is_file():
            rerun_pressure(folder, args.rerun.resolve())
    if args.saved:
        check_saved(folder, args.saved)
    if args.edge:
        offline(folder, args.edge.resolve(), args.rerun or args.saved)
