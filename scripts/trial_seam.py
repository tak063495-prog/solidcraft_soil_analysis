"""Pair the two sides of the joint by initial coordinates and element connectivity."""

import base64
import json
import math
from pathlib import Path

if __package__:
    from . import trial_release
else:
    import trial_release

CASES = ("WetCycle", "WetRefined", "SeepageReset")
STAGES = (
    "initial_equilibrated",
    "shear",
    "open",
    "recontact",
    "reverse",
    "reload",
    "return",
)
WATER = (STAGES[0], "flow", *STAGES[1:], "hydrostatic_reset")
GRID = tuple((x, y, 0.5) for y in (1, 0.5, 0) for x in (0, 0.5, 1))


def pairs(mesh):
    if mesh["axis"] != "z_up" or mesh["units"] != "m-kN-kPa":
        raise ValueError("unsupported joint coordinates")
    nodes = mesh["nodes"]
    sides = []
    for name, limits in (("Seam:a", (0, 0.5)), ("Seam:b", (0.5, 1))):
        ids = mesh["node_sets"][name]
        if len(ids) != len(GRID) or any(
            type(i) is not int or not 0 <= i < len(nodes) for i in ids
        ):
            raise ValueError("invalid interface node list")
        plane = {tuple(nodes[i]): i for i in ids}
        if set(plane) != set(GRID):
            raise ValueError("missing or duplicated joint point")
        for i in ids:
            z = [nodes[k][2] for tet in mesh["tetrahedra10"] if i in tet for k in tet]
            if not z or (min(z), max(z)) != limits:
                raise ValueError("incorrect joint side")
        sides.append(plane)
    return [[sides[0][p], sides[1][p], *p] for p in GRID]


def catalog(samples):
    cases = [s for s in samples if s["id"] in CASES]
    if tuple(s["id"] for s in cases) != CASES:
        raise ValueError("wrong joint samples")
    result = {"cases": []}
    for s in cases:
        mesh = json.loads(base64.b64decode(s["downloads"]["mesh.json"], validate=True))
        grid = pairs(mesh)
        if result.setdefault("grid", grid) != grid:
            raise ValueError("inconsistent node numbering")
        names = tuple(f["name"] for f in s["frames"])
        if names != (WATER if s["id"] == CASES[2] else STAGES):
            raise ValueError("incorrect loading sequence")
        fields = []
        for name, u in zip(names, s["displacements_m"], strict=True):
            if len(u) != len(mesh["nodes"]):
                raise ValueError("wrong node count")
            values = []
            for a, b, *_ in grid:
                for i in (a, b):
                    if len(u[i]) != 3 or not all(
                        type(v) in (int, float) and math.isfinite(v) for v in u[i]
                    ):
                        raise ValueError("invalid joint displacement")
                values.append([u[a], u[b]])
            fields.append({"name": name, "values": values})
        result["cases"].append({"id": s["id"], "title": s["title"], "frames": fields})
    return result


def render(samples, *, version=trial_release.CURRENT):
    legacy = version == "1.18"
    template = Path(__file__).with_name("trial_seam.html").read_text(encoding="utf8")
    template = template.replace("試用版 __VERSION__", trial_release.label(version))
    template = template.replace(
        "__POINT_LINK__",
        ""
        if legacy
        else '<a id="joint" target="_blank" rel="noopener">積分点の比較 ↗</a>',
    )
    template = template.replace(
        "__POINT_ROUTE__",
        ""
        if legacy
        else """
  const base=sample===2?s:cases[1-sample];
  $("joint").href="joint.html#"+[s.id,index,base.id,sample===2?Math.max(0,index-1):index,0,"status","to","all"].join("/");""",
    )
    if template.count("__SEAM__") != 1:
        raise ValueError("unexpected joint template")
    payload = json.dumps(
        catalog(samples), allow_nan=False, ensure_ascii=False, separators=(",", ":")
    )
    return template.replace("__SEAM__", payload.replace("<", r"\u003c")).encode()
