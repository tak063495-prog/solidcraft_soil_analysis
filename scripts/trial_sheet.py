"""Cross-check headline quantities against the saved vectors for the print view."""

import json
import math
import re
from pathlib import Path

if __package__:
    from . import trial_release
else:
    import trial_release

ORDER = ("Column", "MccColumn", "WetCycle", "WetRefined", "SeepageReset")
LABEL = {
    "initial_equilibrated": "初期釣り合い",
    "small_reload": "載荷",
    "small_unload": "除荷",
    "flow": "浸透流",
    "shear": "せん断",
    "open": "開離",
    "recontact": "再接触",
    "reverse": "反転",
    "reload": "再載荷",
    "return": "復帰",
    "hydrostatic_reset": "静水圧に戻す",
}


def check_vectors(f, vectors, expected):
    if (
        len(vectors) != expected
        or f["active_nodes"] != expected
        or any(
            len(row) != 3 or not all(math.isfinite(x) for x in row) for row in vectors
        )
    ):
        raise ValueError("invalid nodal displacements")
    norms = [math.hypot(*u) * 1000 for u in vectors]
    vertical = [u[2] * 1000 for u in vectors]
    for values, key, extreme in (
        (norms, "max_total_norm", max),
        (vertical, "min_total_z", min),
    ):
        node = f[key + "_node"]
        result = extreme(values)
        # The solver and Python can use different intermediate rounding for norms.
        if (
            type(node) is not int
            or not 0 <= node < expected
            or not math.isfinite(result)
            or any(
                abs(result - x) > 4 * math.ulp(result) or not math.isfinite(x)
                for x in (values[node], f[key + "_mm"])
            )
        ):
            raise ValueError("inconsistent displacement extreme")


def render(samples, *, version=trial_release.CURRENT):
    if [s["id"] for s in samples] != list(ORDER):
        raise ValueError("unexpected sample order")
    data = []
    for s, count in zip(samples, (3, 3, 7, 7, 9), strict=True):
        item = {
            k: s[k]
            for k in (
                "id",
                "title",
                "accepted",
                "rejected",
                "fingerprint",
                "frames",
                "displacements_m",
            )
        }
        if len(s["frames"]) != count or not re.fullmatch(
            "[0-9a-f]{64}", s["fingerprint"]
        ):
            raise ValueError("invalid result sheet")
        for i, (f, vectors) in enumerate(
            zip(s["frames"], s["displacements_m"], strict=True)
        ):
            if f["frame_index"] != i or f["name"] not in LABEL:
                raise ValueError("unexpected stage")
            check_vectors(f, vectors, 12 if count == 3 else 54)
        data.append(item)
    source = Path(__file__).with_suffix(".html").read_text(encoding="utf8")
    source = source.replace("試用版 __VERSION__", trial_release.label(version))
    if source.count("__SHEETS__") != 1:
        raise ValueError("invalid result template")
    payload = json.dumps(
        [data, LABEL], ensure_ascii=False, allow_nan=False, separators=(",", ":")
    )
    return source.replace("__SHEETS__", payload.replace("<", r"\u003c")).encode()
