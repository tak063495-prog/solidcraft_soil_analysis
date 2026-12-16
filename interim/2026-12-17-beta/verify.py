"""Audit the expanded Beta 2 numerical archive. No conic optimizer is used."""

import argparse
import hashlib
import sys
from pathlib import Path

import controls
import numpy as np
from static import section, verify_discrete

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1] / "scripts"))
from trial_validation import contact, evidence, require, slope


def audit(root, exe):
    paths, fixed, static = (
        evidence("controls.json"),
        evidence("slope.json"),
        evidence("static.json"),
    )
    for name in ("contact.json.gz", "static.json", "controls.json"):
        raw = (HERE / name).read_bytes()
        expected = raw.replace(b"\r\n", b"\n") if name.endswith(".json") else raw
        require((root / name).read_bytes() == expected, "different archive evidence")
    contact(evidence("contact.json.gz"))
    slope(paths, fixed, static)
    require(section() == static["section"], "static support or work bounds changed")
    src = root / "original.npz"
    require(
        hashlib.sha256(src.read_bytes()).hexdigest() == fixed["sha256"],
        "different F=1.35 source",
    )
    with np.load(root / "stress.npz", allow_pickle=False) as a:
        stress = a["stress"]
        require(
            stress.shape == (19200, 4) and np.isfinite(stress).all(), "invalid stress"
        )
        calculated = verify_discrete(src, stress)
        for key, val in static["independent"].items():
            np.testing.assert_allclose(calculated[key], val, rtol=1.0e-9, atol=1.0e-10)
    require(controls.controls(root, exe) == paths, "control history changed")
    actual, _ = controls.inspect(src, exe, 135, 16, fixed["mesh"])
    require(actual["rust"] == fixed["rust"], "limit path changed")
    np.testing.assert_allclose(
        actual["history"],
        np.array(fixed["history"])[:, [0, 2, 3]],
        rtol=0,
        atol=1.0e-11,
    )
    print(
        "Verified all six Tri6 histories, static bounds, original mesh stress and contact archive."
    )


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("folder", type=Path)
    p.add_argument("exe", type=Path)
    a = p.parse_args()
    if not __debug__:
        p.error("assertions required")
    audit(a.folder, a.exe)
