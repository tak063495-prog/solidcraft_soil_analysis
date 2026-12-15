"""Build the offline quadrature-point comparison from the checked contact reports."""

import json
import math
import re
from pathlib import Path

if __package__:
    from . import trial_release
    from .trial_seam import CASES, STAGES, WATER
else:
    import trial_release
    from trial_seam import CASES, STAGES, WATER

FIELDS = ("pressure", "water", "total", "opening", "slip", "shear", "limit", "gap")
STATUS = ("stick", "slip", "open")


def source(text, name):
    marker = '<script id="' + name + '" type="application/json">'
    if text.count(marker) != 1:
        raise ValueError("missing or duplicate report data")
    return json.loads(text.split(marker, 1)[1].split("</script>", 1)[0])


def number(value):
    return type(value) in (float, int) and math.isfinite(value)


def match(a, b):
    if (
        not number(a)
        or not number(b)
        or not math.isclose(a, b, rel_tol=1e-13, abs_tol=1e-13)
    ):
        raise ValueError("contact fields disagree")


def geometry(points, count):
    if len(points) != count:
        raise ValueError("unexpected quadrature count")
    seen = set()
    for p in points:
        face = p["face"]
        x, y, z = p["xyz"]
        w = p["weight"]
        if (
            p["joint"] != "Seam"
            or type(face) is not int
            or face not in (0, 1)
            or p["owners"] != ([3, 7] if face == 0 else [4, 6])
            or not all(map(number, (x, y, z, w)))
            or not (0 < x < 1 and 0 < y < 1 and z == 0.5)
            or not (x < y if face == 0 else x > y)
            or w <= 0
            or (x, y) in seen
        ):
            raise ValueError("invalid quadrature point")
        seen.add((x, y))
    for face in (0, 1):
        match(math.fsum(p["weight"] for p in points if p["face"] == face), 0.5)


def field(v, previous):
    if (
        v["status"] not in STATUS
        or v["source"] != "continuous"
        or not all(number(v[k]) for k in FIELDS)
        or any(v[k] < 0 for k in FIELDS if k != "gap")
        or v["slip"] < previous
        or v["shear"] > v["limit"] + 1e-10
        or (v["status"] == "open") != (v["opening"] > 0)
    ):
        raise ValueError("invalid contact observation")
    match(v["pressure"] + v["water"], v["total"])
    match(max(0, v["gap"]), v["opening"])
    match(max(0, -1000 * v["gap"]), v["pressure"])
    match(0.3 * v["pressure"], v["limit"])
    if v["status"] == "slip":
        match(v["shear"], v["limit"])
    return {k: v[k] for k in ("status", *FIELDS)}


def case(folder, key):
    report = source((folder / key / "report.html").read_text(encoding="utf8"), "report")
    (html,) = [p["html"] for p in report["pages"] if p["label"] == "接触面"]
    d = source(html, "source")
    if (
        not d["wet"]
        or d["birth"]
        or d["schema"] != "soil-fem-stage-result/13"
        or d["sha256"] != report["result"]
        or not re.fullmatch("[a-f0-9]{64}", d["meshHash"])
    ):
        raise ValueError("wrong contact source")
    points = d["points"]
    water = key == CASES[2]
    geometry(points, 864 if water else 32)
    frames = []
    prior = [0] * len(points)
    area = math.fsum(p["weight"] for p in points)
    for i, (name, f, summary) in enumerate(
        zip(WATER if water else STAGES, d["frames"], report["frames"], strict=True)
    ):
        if f["name"] != name or summary["name"] != name or summary["frame_index"] != i:
            raise ValueError("wrong contact frame")
        values = [field(v, s) for v, s in zip(f["values"], prior, strict=True)]
        prior = [v["slip"] for v in values]
        match(summary["active_joint_m2"], area)
        for status, column in (
            ("open", "opening_percent"),
            ("slip", "sliding_percent"),
        ):
            subset = math.fsum(
                p["weight"]
                for p, v in zip(points, values, strict=True)
                if v["status"] == status
            )
            match(summary[column], 100 * subset / area)
        pressure = (
            math.fsum(
                p["weight"] * v["pressure"] for p, v in zip(points, values, strict=True)
            )
            / area
        )
        match(summary["effective_contact_kpa"], pressure)
        frames.append({"name": name, "values": values})
    return {"id": key, "mesh": d["meshHash"], "points": points, "frames": frames}


def verify_result(data, solver):
    """Check every quantity against its full precision solver record."""
    if solver["provenance"]["mesh_sha256"] != data["mesh"]:
        raise ValueError("different solver mesh")
    for p, q in zip(data["points"], solver["joint_integration_points"], strict=True):
        if (
            p["joint"] != q["joint_id"]
            or p["xyz"] != q["position_m"]
            or p["face"] != q["face_index"]
            or p["weight"] != q["weight_m2"]
            or p["owners"] != [q["owner_a"], q["owner_b"]]
        ):
            raise ValueError("different solver point")
    for f, g in zip(data["frames"], solver["frames"], strict=True):
        if f["name"] != g["name"]:
            raise ValueError("different solver frames")
        rows = g["joint_results"]["points"]
        states = g["state"]["joints"]["points"]
        for i, (v, row, state) in enumerate(
            zip(f["values"], rows, states, strict=True)
        ):
            if not row["active"] or row["index"] != i or state["status"] != v["status"]:
                raise ValueError("different solver status")
            water = row["hydraulic"]
            expected = (
                water["effective_contact_pressure_kpa"],
                water["physical_pore_pressure_kpa"],
                water["total_normal_pressure_kpa"],
                row["opening_m"] * 1000,
                state["accumulated_plastic_slip_m"] * 1000,
                math.hypot(*row["shear_traction_kpa"]),
                water["friction_limit_kpa"],
                row["gap_m"] * 1000,
            )
            for k, x in zip(FIELDS, expected, strict=True):
                match(v[k], x)


def catalog(folder):
    data = [case(folder, key) for key in CASES]
    if len({s["mesh"] for s in data}) != 1 or data[0]["points"] != data[1]["points"]:
        raise ValueError("incompatible paired quadrature")
    return data


def render(folder, *, version=trial_release.CURRENT):
    template = Path(__file__).with_suffix(".html").read_text(encoding="utf8")
    template = template.replace("試用版 __VERSION__", trial_release.label(version))
    if template.count("__QUADRATURE__") != 1:
        raise ValueError("wrong point view template")
    data = json.dumps(
        catalog(folder), ensure_ascii=False, allow_nan=False, separators=(",", ":")
    )
    return template.replace("__QUADRATURE__", data.replace("<", r"\u003c")).encode()
