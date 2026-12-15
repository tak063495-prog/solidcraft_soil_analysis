"""Add the controlled shear-floor comparison to a new offline C-01 report."""

from bridge_view import catalog as prior
from bridge_view import run
from loading_view import HERE, ORIGINAL, describe, read
from shear_floor_audit import FLOORS, OUT, validate

PAGE = HERE / "shear-floor.html"


def catalog():
    data = prior()
    latest = read(OUT)
    validate(latest)
    base = read(ORIGINAL)
    for mode, n in FLOORS.items():
        key = f"shear{n}"
        label = f"初期せん断の下限 {n}・{2 * n}・{4 * n}"
        data["notes"][key] = (
            f"再接触の下限 12・24・48 を維持し、初期せん断の下限だけを {n}・{2 * n}・{4 * n} に変更しました。"
            "全点滑り後と全点接触後の刻みの上限はそのままです。差の縮小は元の基準と比べます。"
        )
        data["cases"][key] = describe(
            key, latest["cases"][mode]["trial"], base, label=label
        )
    return {**data, "initial": "shear12"}


if __name__ == "__main__":
    run(PAGE, catalog, __doc__)
