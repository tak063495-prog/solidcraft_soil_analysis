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
    "c01/recontact-points.html": (
        OPENING,
        "3202d3900d994f9db37abb6074d2e80d7ccae5761804863db372dc62b05324ee",
    ),
    "c02/probe-view.html": (
        SLIP,
        "94776081342d3f5a80202090aed1bbe146e5949830bc9ecb983d02faa8e4a36c",
    ),
    "c02/shear.html": (
        SLIP + "/contact-travel",
        "d657386a113f6c49d05f67e65d3d78888a1826e3755346ca006f1694fcebbda0",
    ),
    "c02/reclosure.html": (
        SLIP + "/contact-travel",
        "15a157ed9cf60ef38ae3e6207383db5436d91c0d298ef81cf896069729930ea8",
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


# Recognize only the original six-page menu when rechecking a 1.5 distribution.
MENU_15 = "066682dad12ab5c6e9943021044aa50a4ec041b6bc2daca5c03896a75c854f40"
REPORTS_15 = (
    "c01/partial-factors.html",
    "c01/partial-view.html",
    "c01/opening-matrix.html",
    "c02/probe-view.html",
    "c02/history.html",
    "c02/index.html",
)


def contents(source=INTERIM, *, legacy_menu=None):
    if legacy_menu is None:
        home = TEMPLATE.read_bytes().replace(b"\r\n", b"\n")
        reports = REPORTS
    else:
        if hashlib.sha256(legacy_menu).hexdigest() != MENU_15:
            raise ValueError("wrong 1.5 contact menu")
        home = legacy_menu
        reports = REPORTS_15
    data = {"index.html": home}
    for name in reports:
        folder, expected = REPORTS[name]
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
