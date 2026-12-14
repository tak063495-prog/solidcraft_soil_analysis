"""Bundle the audited, read-only contact comparisons without the large raw solves."""

import hashlib
from pathlib import Path

INTERIM = Path(__file__).resolve().parents[1] / "interim"
OPENING = "2026-12-13-c01-substeps"
SLIP = "2026-12-12-contact-trace"
TEMPLATE = Path(__file__).with_suffix(".html")
# Keep both C-02 travel pages together: history.html links to index.html.
REPORTS = {
    "c01/partial-factors.html": (
        OPENING,
        "f26edd6aa77f00c7bcf5dfa158de03e958b1c22aafb6e02c387aad84c7b88aa9",
    ),
    "c01/partial-view.html": (
        OPENING,
        "af3b4a106438c8dad7608c80237527526c1d342e05530592879cfe28d6478401",
    ),
    "c01/opening-matrix.html": (
        OPENING,
        "32ad3c7cbcee3e604e729d401653242e30dc6565e29a2f2e7843f32118503012",
    ),
    "c02/probe-view.html": (
        SLIP,
        "94776081342d3f5a80202090aed1bbe146e5949830bc9ecb983d02faa8e4a36c",
    ),
    "c02/history.html": (
        SLIP + "/contact-travel",
        "b539923b26b38cdad7003fa00ce0934b9aca280e1c09c0b2a8daefc8d0ccd625",
    ),
    "c02/index.html": (
        SLIP + "/contact-travel",
        "ea6b53bdc089e80d0a75a68cc7618ee93f362767ae11bb6511d5bde435017159",
    ),
}


def contents(source=INTERIM):
    home = TEMPLATE.read_bytes().replace(b"\r\n", b"\n")
    data = {"index.html": home}
    for name, (folder, expected) in REPORTS.items():
        if home.count(f'href="{name}"'.encode()) != 1:
            raise ValueError("wrong contact navigation: " + name)
        raw = (source / folder / Path(name).name).read_bytes().replace(b"\r\n", b"\n")
        if hashlib.sha256(raw).hexdigest() != expected:
            raise ValueError("contact comparison changed: " + name)
        data[name] = raw
    return data


def include(target):
    data = contents()
    target.mkdir()
    for name, raw in data.items():
        path = target / name
        path.parent.mkdir(parents=True, exist_ok=True)
        with path.open("xb") as stream:
            stream.write(raw)
