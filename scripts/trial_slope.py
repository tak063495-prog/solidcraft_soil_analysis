"""Pack a verified slope history using only the Python standard library.

The independent analysis builds the site map from the pinned mesh. The trial
builder uses that map to reorder free components, with no solver imports.
"""

import base64
import gzip
import hashlib
import json
from pathlib import Path

TEMPLATE = Path(__file__).with_suffix(".html")
REPORTS = ("accepted-gravity/index.html", "held-nodes.html", "equilibrium.html")
FINE = TEMPLATE.parents[1] / "interim" / "2026-12-12-griffiths-levels"
FINE_REPORTS = {
    "fine-section.html": "4b26c4597688129a47989046c88b784e30ab0a137adaf8ecae5569335f949b5b",
    "fine-compare.html": "1d81ce66ae5d7767bb7619ddced2211f4327cac86a2a8f78d21edeb31e1c7416",
}
FULL_REPORTS = {
    "full-results.html": "25bff0b16763496ff685ed29d42353f2bc07de6b0d6bf019858d1e451443d07f",
    "full-view.html": "02c009a6ff968bc34571ffa191981bd8b924ddbb813b7d80d642af4d42602a59",
    "error-change.html": "00bbd51398acab27a4db99ec77febba1fa09f11a369b85198d95e843a8cb8a63",
}


def checked(raw, expected, name):
    if hashlib.sha256(raw).hexdigest() != expected:
        raise ValueError("slope data changed: " + name)
    return raw


def render(info, sites, fields):
    template = TEMPLATE.read_text(encoding="utf8")
    token = "__HISTORY__"
    if template.count(token) != 1:
        raise ValueError("unexpected slope template")
    payload = json.dumps(
        {
            "info": info,
            "points": sites,
            "fields": base64.b64encode(fields).decode("ascii"),
        },
        allow_nan=False,
        sort_keys=True,
        separators=(",", ":"),
    )
    if "<" in payload:
        raise ValueError("unsafe slope data")
    return template.replace(token, payload).encode()


def field_order(sites):
    """Return each free component's destination in [site, depth, x/z] order."""
    nodes = {}
    for i, site in enumerate(sites):
        for d, node in enumerate(site["nodes"]):
            if node in nodes:
                raise ValueError("duplicate section node")
            nodes[node] = (i, d)
    if sorted(nodes) != list(range(9963)):
        raise ValueError("missing section nodes")
    order = []
    for n in range(len(nodes)):
        i, d = nodes[n]
        for k, fixed in enumerate(sites[i]["fixed"]):
            if not fixed:
                order.append(8 * ((i * 3 + d) * 2 + k))
    if len(order) != 19320:
        raise ValueError("wrong number of free components")
    return order


def reconstruct(source):
    info = json.loads((source / "depth-history.json").read_bytes())
    if (
        info["schema"] != "solidcraft-slope-depth/1"
        or info["count"] != 3321
        or [s["step"] for s in info["steps"]] != list(range(4068, 4097))
    ):
        raise ValueError("expected the full slope history")
    raw = gzip.decompress((source / "depth-sites.json.gz").read_bytes())
    sites = json.loads(checked(raw, info["sites_sha256"], "site layout"))
    order = field_order(sites)
    parts = []
    for row in info["steps"]:
        step = row["step"]
        name = "4068-old.bin.gz" if step == 4068 else f"{step}/absolute.bin.gz"
        field = gzip.decompress((source / "accepted-gravity" / name).read_bytes())
        checked(field, row["displacement"], name)
        # All prescribed x/z components are zero. The remaining entries are
        # stored as little-endian doubles and copied without numeric conversion.
        out = bytearray(len(sites) * 3 * 2 * 8)
        for src, dest in zip(range(0, len(field), 8), order, strict=True):
            out[dest : dest + 8] = field[src : src + 8]
        parts.append(out)
    raw = checked(b"".join(parts), info["field_sha256"], "all displacements")
    return info, sites, raw


VARIANCE = {
    "depth-variance.html": "9a46730d296f942d8bf656671c605e2bcdad2eeda3d3ff6ad00ce5ef37efb579"
}


def fine_reports(home, source=FINE, *, independent=True, variance=True):
    reports = FINE_REPORTS | FULL_REPORTS if independent else FINE_REPORTS
    if independent and variance:
        reports = reports | VARIANCE
    for name, digest in reports.items():
        if home.count(f'href="{name}"'.encode()) != 1:
            raise ValueError("wrong slope navigation: " + name)
        raw = (source / name).read_bytes().replace(b"\r\n", b"\n")
        yield name, checked(raw, digest, name)


def include(source, target):
    info, sites, fields = reconstruct(source)
    if set(info["links"]) != set(REPORTS):
        raise ValueError("unexpected slope reports")
    target.mkdir()
    for name in REPORTS:
        raw = (source / name).read_bytes().replace(b"\r\n", b"\n")
        checked(raw, info["links"][name], name)
        dest = target / name
        dest.parent.mkdir(parents=True, exist_ok=True)
        with dest.open("xb") as f:
            f.write(raw)
    home = render(info, sites, fields)
    for name, raw in fine_reports(home):
        with (target / name).open("xb") as f:
            f.write(raw)
    with (target / "index.html").open("xb") as f:
        f.write(home)
