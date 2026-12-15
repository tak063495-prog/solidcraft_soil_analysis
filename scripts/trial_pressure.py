"""Generate independent pressure/unload runs and verify the surface response."""

import base64
import contextlib
import csv
import io
import json
import math
import subprocess
import sys
import tempfile
from pathlib import Path

COLUMNS = ("Column", "MccColumn")
TICKS = range(1, 21)
NAMES = ("initial_equilibrated", "small_reload", "small_unload")
FIELDS = (
    "pressure_kpa",
    "loaded_mm",
    "remaining_mm",
    "rebound_mm",
    "maximum_force_ratio",
    "accepted",
    "rejected",
)


def require(value, message):
    if not value:
        raise ValueError(message)


def deck(template, tick):
    require(type(tick) is int and tick in TICKS, "pressure outside the catalog")
    data = json.loads(template)
    stages = data["stages"]
    marker = b'"target_pressure_kpa": 1.0'
    require(
        len(stages) == 2
        and all(s["kind"] == "pressure" for s in stages)
        and tuple(s["name"] for s in stages) == NAMES[1:]
        and [s["target_pressure_kpa"] for s in stages] == [1, 0]
        and template.count(marker) == 1,
        "unexpected pressure program",
    )
    stages[0]["target_pressure_kpa"] = tick / 4
    raw = template.replace(
        marker, b'"target_pressure_kpa": ' + str(tick / 4).encode("ascii")
    )
    require(json.loads(raw) == data, "changed more than the loading pressure")
    return raw


def measure(result, verification, top, pressure):
    frames = result["frames"]
    checks = verification["frames"]
    require(
        result["complete"] is True
        and result["failure_reason"] is None
        and [f["name"] for f in frames] == list(NAMES)
        and [a["stage"] for a in checks] == list(NAMES)
        and [f["state"]["surface_pressure_kpa"] for f in frames] == [0, pressure, 0]
        and verification["vtu_roundtrip"] == "passed"
        and verification["raw_integration_point_roundtrip"] == "passed",
        "incomplete or different stage sequence",
    )
    require(len(top) == len(set(top)) == 4 and min(top) >= 0, "unexpected top nodes")
    reference = result["reference_displacement_m"]
    tolerance = result["case"]["settings"]["relative_force_tolerance"]
    require(tolerance == 1e-8, "changed force tolerance")
    values = []
    ratios = []
    for frame, check in zip(frames, checks, strict=True):
        displacements = frame["state"]["displacement_m"]
        monitor = frame["monitors"]["surface"]
        mean = math.fsum(displacements[i][2] - reference[i][2] for i in top) / len(top)
        require(
            monitor["active_node_count"] == len(top)
            and math.isfinite(mean)
            and math.isclose(
                mean, monitor["mean_displacement_z_m"], rel_tol=1e-12, abs_tol=1e-16
            ),
            "surface monitor does not match nodal mean",
        )
        values.append(-1000 * mean)
        ratios.extend(
            [frame["relative_force_residual"], check["independent_force_residual"]]
        )
    require(
        values[0] == 0 and all(0 <= r <= tolerance for r in ratios),
        "initial offset or force check failed",
    )
    attempts = result["attempts"]
    require(
        all(
            a["accepted"] is True
            or (
                a["accepted"] is False
                and a["committed_state_unchanged_on_rejection"] is True
            )
            for a in attempts
        ),
        "invalid attempt",
    )
    accepted = sum(a["accepted"] for a in attempts)
    return dict(
        zip(
            FIELDS,
            (
                pressure,
                values[1],
                values[2],
                values[1] - values[2],
                max(ratios),
                accepted,
                len(attempts) - accepted,
            ),
            strict=True,
        )
    )


def settlement_profile(result, mesh):
    """Downward change in mm, ordered by elevation then y and x."""
    expected = [[x, y, z] for z in (0, 0.5, 1) for y in (0, 1) for x in (0, 1)]
    require(
        mesh["nodes"] == expected
        and sorted(mesh["node_sets"]["top"]) == list(range(8, 12)),
        "unexpected column geometry",
    )
    ref = result["reference_displacement_m"]
    frames = result["frames"]
    require(
        len(ref) == 12
        and tuple(f["name"] for f in frames) == NAMES
        and frames[0]["state"]["displacement_m"] == ref,
        "invalid settlement reference",
    )

    def vertical(state):
        require(
            len(state) == 12
            and all(
                len(v) == 3 and type(v[2]) in (int, float) and math.isfinite(v[2])
                for v in state
            ),
            "invalid vertical field",
        )
        return [v[2] for v in state]

    initial = vertical(ref)
    data = []
    for frame in frames[1:]:
        current = vertical(frame["state"]["displacement_m"])
        values = [1000 * (a - b) for a, b in zip(initial, current, strict=True)]
        require(all(map(math.isfinite, values)), "invalid settlement")
        data.append(values)
    return data


def generate(root, solver, samples, fingerprint, report):
    """Use the packaged solver. Keep each trial independent, even at 1 kPa."""
    if not __debug__:
        raise ValueError("independent stage verification requires enabled assertions")
    sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "tools"))
    try:
        from export_stages import export
        from verify_stage_package import verify

        all_cases = {}
        for sample in COLUMNS:
            original = next(s for s in samples if s["id"] == sample)
            src = root / sample
            mesh = src / "mesh.json"
            ground = src / "ground.json"
            top = json.loads(mesh.read_bytes())["node_sets"]["top"]
            template = (src / "stages.json").read_bytes()
            rows = []
            for tick in TICKS:
                raw = deck(template, tick)
                with tempfile.TemporaryDirectory(dir=root.parent) as temp:
                    work = Path(temp)
                    stages = work / "stages.json"
                    stages.write_bytes(raw)
                    result = work / "stage-results.json"
                    subprocess.run(
                        [solver, "solve-stages", mesh, ground, stages, result],
                        check=True,
                        stdout=subprocess.DEVNULL,
                    )
                    with contextlib.redirect_stdout(io.StringIO()):
                        export(mesh, result, work / "results")
                        verify(mesh, ground, result, work / "results", solver=solver)
                    data = result.read_bytes()
                    check = json.loads((work / "stage-verification.json").read_bytes())
                    decoded = json.loads(data)
                    row = measure(decoded, check, top, tick / 4)
                    row["profile_mm"] = settlement_profile(
                        decoded, json.loads(mesh.read_bytes())
                    )
                    value = fingerprint(data)
                    if tick == 4:
                        require(
                            value == original["fingerprint"],
                            "1 kPa result differs from bundled example",
                        )
                        filename = "report.html"
                    else:
                        filename = f"load-{tick / 4:.2f}.html"
                        with contextlib.redirect_stdout(io.StringIO()):
                            content = report(work, solver, src, tick)
                        (src / filename).write_bytes(content)
                    rows.append(
                        row
                        | {
                            "report": sample + "/" + filename,
                            "fingerprint": value,
                            "deck": base64.b64encode(raw).decode("ascii"),
                        }
                    )
            all_cases[sample] = rows
            print(sample, len(rows), "verified pressures", flush=True)
    finally:
        sys.path.pop(0)
    require(
        len({r["fingerprint"] for rows in all_cases.values() for r in rows})
        == len(TICKS) * len(COLUMNS),
        "duplicate reference results",
    )
    return all_cases


def table(data):
    stream = io.StringIO(newline="")
    writer = csv.writer(stream)
    writer.writerow(("sample", *FIELDS))
    for sample in COLUMNS:
        for row in data[sample]:
            writer.writerow((sample, *(row[key] for key in FIELDS)))
    return stream.getvalue().encode()


def render(data):
    source = Path(__file__).with_name("trial_pressure.html").read_text(encoding="utf8")
    require(source.count("__PRESSURE__") == 1, "unexpected pressure template")
    require(source.count("__PROFILE_VIEW__") == 1, "unexpected profile template")
    source = source.replace(
        "__PROFILE_VIEW__",
        Path(__file__).with_name("trial_profile.js").read_text(encoding="utf8"),
    )
    payload = json.dumps(
        {"cases": data, "csv": base64.b64encode(table(data)).decode("ascii")},
        allow_nan=False,
        separators=(",", ":"),
    )
    return source.replace("__PRESSURE__", payload.replace("<", r"\u003c")).encode()
