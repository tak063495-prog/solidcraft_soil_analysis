"""Condense the C-01 3-level decisions and independent force checks."""

import json
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "2026-12-15-paths"))
from contact import FLOORS, LEVELS, assess, read, summarize


def record(root, mode):
    path = root / (mode + ".json")
    data = read(path)
    # Replay field, receipt, stage-cap and dissipation checks before storing.
    if data != assess(root, mode):
        raise ValueError("changed assessment")
    result = summarize(path)
    if result != read(root / ("c01-" + mode + ".json")):
        raise ValueError("changed verdict")
    result["floors_at_256"] = FLOORS[mode]
    result["reassembled"] = {}
    for n in LEVELS:
        row = data["trial"]["levels"][str(n)]
        a = row["reassembly"]
        if not (row["complete"] and row["within_cap"] and a["measured"] == 7 * 256):
            raise ValueError("incomplete C-01 history")
        result["reassembled"][str(n)] = {
            "points": a["measured"],
            "accepted": row["accepted"],
            "worst_force": a["maxima"]["force_residual_ratio"],
            "worst_reaction_kn": a["maxima"]["reaction_component_kn"],
            "worst_stress_kpa": a["maxima"]["stress_kpa"],
        }
    return result


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("checks require assertions")
    root = Path(sys.argv[1])
    for mode in sys.argv[2:]:
        if mode not in FLOORS:
            raise ValueError("unknown trial")
        report = record(root, mode)
        (HERE / ("c01-" + mode + ".json")).write_text(
            json.dumps(report, indent=2, allow_nan=False) + "\n",
            encoding="utf-8",
            newline="\n",
        )
        print(
            mode, report["by_stage"], report["smaller"], report["candidate"], flush=True
        )
