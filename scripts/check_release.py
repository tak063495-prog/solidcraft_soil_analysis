"""Quick acceptance test for an extracted, trusted Windows 1.0 build."""

import argparse
import csv
import json
import math
import subprocess
import tempfile
from pathlib import Path

if __package__:
    from . import trial_elastic, trial_plastic
else:
    import trial_elastic
    import trial_plastic


def check_report(folder, pressure):
    result = json.loads((folder / "stage-results.json").read_bytes())
    assert result["complete"] is True
    frames = result["frames"]
    assert [f["state"]["surface_pressure_kpa"] for f in frames] == [0, pressure, 0]
    start = frames[0]["state"]["displacement_m"]
    with (folder / "stages.csv").open(encoding="utf-8-sig", newline="") as stream:
        for frame, row in zip(frames, csv.DictReader(stream), strict=True):
            nodes = frame["state"]["displacement_m"]
            lengths = [math.hypot(*v) for v in nodes]
            change = max(math.dist(a, b) for a, b in zip(nodes, start, strict=True))
            assert row["stage"] == frame["name"]
            assert float(row["pressure_kpa"]) == frame["state"]["surface_pressure_kpa"]
            assert math.isclose(float(row["max_total_mm"]), 1000 * max(lengths))
            assert math.isclose(lengths[int(row["node_index"])], max(lengths))
            assert math.isclose(float(row["max_change_from_first_mm"]), 1000 * change)
            assert math.isclose(float(row["min_z_mm"]), 1000 * min(v[2] for v in nodes))
            assert math.isclose(
                float(row["relative_force_residual"]), frame["relative_force_residual"]
            )
    html = (folder / "result.html").read_text(encoding="utf8")
    assert "__ROWS__" not in html and html.count("<th scope='row'>") == 3


def smoke(folder, output):
    exe = folder / "SolidCraft.exe"

    def run(*args, success=True):
        process = subprocess.run([exe, *args], check=False, capture_output=True)
        assert process.returncode == (0 if success else 1), (args, process.stderr)

    run("--check")
    run("--verify", "Column", output / "standard")
    assert "Column  MATCH" in (output / "standard/run.txt").read_text(
        encoding="utf-8-sig"
    )
    run("--solve-pressure", "MccColumn", "1.37", output / "pressure")
    check_report(output / "pressure", 1.37)
    if '<span class="tag">1.0.1</span>' in (folder / "index.html").read_text(
        encoding="utf8"
    ):
        result = json.loads((output / "pressure/stage-results.json").read_bytes())
        settings = result["case"]["settings"]
        assert settings["mcc_integration"] == "midpoint"
        assert settings["mcc_midpoint_refinement"] is True
    inputs = output / "手元の入力"
    run("--export-input", "Column", inputs)
    stages = inputs / "stages.json"
    data = json.loads(stages.read_bytes())
    data["stages"][0]["target_pressure_kpa"] = 2.13
    stages.write_bytes(json.dumps(data, ensure_ascii=False).encode())
    original = stages.read_bytes()
    run("--solve", inputs, output / "project")
    check_report(output / "project", 2.13)
    assert (
        (output / "project/stages.json").read_bytes() == original == stages.read_bytes()
    )
    run("--solve", inputs, output / "project", success=False)
    run("--solve-pressure", "Column", "5.01", output / "invalid", success=False)
    assert not (output / "invalid").exists()
    trial_elastic.verify(folder, output / "elastic")
    trial_plastic.verify(folder, output / "plastic")
    print(
        "Standard match, 1.37 kPa, edited 2.13 kPa, report/CSV, output and range guards OK"
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("folder", type=Path)
    parser.add_argument("--output", type=Path)
    args = parser.parse_args()
    if not __debug__:
        parser.error("enable assertions")
    if args.output:
        args.output.mkdir()
        smoke(args.folder.resolve(), args.output.resolve())
    else:
        with tempfile.TemporaryDirectory() as tmp:
            smoke(args.folder.resolve(), Path(tmp))
