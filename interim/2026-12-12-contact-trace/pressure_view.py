"""Build an offline comparison of two independently audited normal depths."""

import argparse
import json
from pathlib import Path

from pressure_report import HERE, arrays, load, report


def data():
    from compare_wet_joint_quadrature import references

    _, clock, _ = references()
    payload = {"stages": clock[:, 0].astype(int).tolist(), "traces": {}}
    for depth in (8, 9):
        primary = HERE / f"balance-{depth}"
        check = report(primary, depth)
        if check != load(primary / "comparison.json"):
            raise ValueError("different equilibrium report")
        for side, history in check["sides"].items():
            values = arrays(primary / side / "replay.npz", history["audit"]["replay"])[
                "checks"
            ]
            payload["traces"][f"{side}-{depth}"] = values[:, :3].tolist()
    return payload


def render(payload):
    template = (HERE / "pressure-view-template.html").read_text(encoding="utf8")
    if template.count("__PRESSURE__") != 1:
        raise ValueError("changed template marker")
    raw = json.dumps(payload, allow_nan=False, separators=(",", ":"))
    return template.replace("__PRESSURE__", raw).encode()


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("output", type=Path)
    cli.add_argument("--check", action="store_true")
    args = cli.parse_args()
    if not __debug__:
        raise ValueError("assertions required")
    content = render(data())
    if args.check:
        if args.output.read_bytes() != content:
            raise ValueError("different offline report")
    else:
        with args.output.open("xb") as f:
            f.write(content)
