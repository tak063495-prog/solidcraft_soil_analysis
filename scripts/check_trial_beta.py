"""Offline beta acceptance checks for the Windows batch and browser result reader."""

import json
import re
import shutil
import subprocess
import tempfile
from pathlib import Path

if __package__:
    from . import trial_pack as pack
else:
    import trial_pack as pack


def validate_reader(home, catalog):
    assert (pack.HERE / "trial_result.js").read_text(encoding="utf8") in home
    (data,) = re.findall(r"^const samples=(.+);$", home, re.MULTILINE)
    samples = json.loads(data)
    assert [s["id"] for s in samples] == list(pack.SAMPLES)
    assert tuple(catalog) == tuple(s["id"] for s in samples[:2])
    (raw,) = re.findall(r"^const pressureDigests=(.+);$", home, re.MULTILINE)
    digests = json.loads(raw)
    assert digests == [
        [row["fingerprint"] for row in catalog[k]] for k in pack.trial_pressure.COLUMNS
    ]
    for s, row in zip(samples[:2], digests, strict=True):
        assert len(row) == 20 and row[3] == s["fingerprint"]
    # The reader opens a standard example at 1 kPa. Every other match must
    # identify exactly one example and pressure, independent of file names.
    unique = {s["fingerprint"] for s in samples}
    unique.update(value for row in digests for value in row)
    assert len(unique) == 43
    for name in ("resultFile", "resultStatus", "matchedReport", "readResult"):
        assert home.count(f'id="{name}"') == 1


def batch(folder, output):
    cmd = [folder / pack.LAUNCHER, "--run-all", output]
    if output.exists():
        raise FileExistsError(output)
    subprocess.run(cmd, check=True)
    home = (folder / "index.html").read_text(encoding="utf8")
    (raw,) = re.findall(r"^const samples=(.+);$", home, re.MULTILINE)
    summary = (output / "summary.html").read_text(encoding="utf-8-sig")
    assert "5 / 5 例が一致" in summary and summary.count("<strong>一致</strong>") == 5
    assert {p.name for p in output.iterdir()} == {*pack.SAMPLES, "summary.html"}
    for sample in json.loads(raw):
        key = sample["id"]
        result = (output / key / "stage-results.json").read_bytes()
        log = (output / key / "run.txt").read_text(encoding="utf-8-sig")
        assert json.loads(result)["complete"] is True
        assert pack.fingerprint(result) == sample["fingerprint"]
        assert f"{key}  MATCH" in log and log.count(sample["fingerprint"]) == 2
        for name in ("run.txt", "stage-results.json"):
            assert summary.count(f"href='{key}/{name}'") == 1

    def digests():
        return {p: pack.sha(p.read_bytes()) for p in output.rglob("*") if p.is_file()}

    original = digests()
    assert subprocess.run(cmd, check=False, capture_output=True).returncode != 0
    assert digests() == original
    with tempfile.TemporaryDirectory() as tmp:
        # Simulate a corrupt first input, an intact second example, and three
        # missing examples. All failures must be visible, including the exit code.
        root = Path(tmp) / "検査 用"
        for name in ("bin", "Column", "MccColumn"):
            shutil.copytree(folder / name, root / name)
        exe = root / pack.LAUNCHER
        shutil.copyfile(folder / pack.LAUNCHER, exe)
        (root / "Column" / "mesh.json").write_bytes(b"{}")
        failed = root / "一部失敗"
        assert (
            subprocess.run(
                [exe, "--run-all", failed], check=False, capture_output=True
            ).returncode
            == 1
        )
        report = (failed / "summary.html").read_text(encoding="utf-8-sig")
        assert "1 / 5 例が一致" in report and report.count("未完了") == 4
        assert "同梱ファイルが異なります" in report
        assert not (failed / "Column").exists()
        assert "MccColumn  MATCH" in (failed / "MccColumn/run.txt").read_text(
            encoding="utf-8-sig"
        )
    print(
        "5 batch results matched, existing output protected, partial failure reported",
        flush=True,
    )


def inspect(context, folder, width, output):
    page = context.new_page()
    page.set_viewport_size({"width": width, "height": 880})
    page.goto((folder / "index.html").as_uri())
    page.click("#scope")
    assert page.locator("#limits").evaluate("el=>el.open")
    page.click("#how")
    page.click("#readResult")
    assert page.locator("#verify").evaluate("el=>el.open")

    def submit(source, state):
        if isinstance(source, bytes):
            source = {
                "name": "stage-results.json",
                "mimeType": "application/json",
                "buffer": source,
            }
        page.locator("#resultFile").set_input_files(source)
        page.wait_for_selector(f'#resultStatus[data-state="{state}"]')
        assert page.is_visible("#matchedReport") == (state == "match")
        assert page.evaluate("document.documentElement.scrollWidth<=innerWidth")
        return page.get_attribute("#matchedReport", "href")

    if output:
        for key, last in zip(pack.SAMPLES, [2, 2, 6, 6, 8], strict=True):
            path = output / key / "stage-results.json"
            expected = f"#stage/{key}/{last}"
            assert submit(path.resolve(), "match") == expected
            page.click("#matchedReport")
            page.wait_for_url((folder / "index.html").as_uri() + expected)
            # Updating the URL precedes the hashchange handler that draws the stage.
            page.wait_for_selector(f'#report[href="{key}/report.html?step={last}"]')
            assert page.inner_text("#code").endswith(" / " + key)
            assert page.inner_text("#stage").startswith(f"{last:02d} ")
        for key in pack.trial_pressure.COLUMNS:
            for i in range(1, 21):
                path = output / f"{key}-{i}" / "stage-results.json"
                target = f"#stage/{key}/2" if i == 4 else f"pressure.html#{key}/{i}"
                assert submit(path.resolve(), "match") == target
        original = (output / "MccColumn-20/stage-results.json").read_bytes()
        changed_time = re.sub(
            rb'("elapsed_seconds": )[0-9eE.+-]+', rb"\g<1>123.5", original
        )
        target = "pressure.html#MccColumn/20"
        assert original != changed_time and submit(changed_time, "match") == target
        page.click("#matchedReport")
        page.wait_for_selector("#pressure")
        assert page.url.endswith(target) and page.input_value("#pressure") == "20"
        page.goto((folder / "index.html").as_uri() + "#verify")
        assert submit(original, "match") == target
        assert submit(original + b" ", "error") is None
    for invalid in (b"{}", b"\xff"):
        assert submit(invalid, "error") is None
    page.close()
    print(width, "offline result reader OK", flush=True)
