"""Replay archived, normalized NC-01 material calls, without advancing the global solve."""

import argparse
import json
import math
import subprocess
import sys
from collections import Counter
from pathlib import Path

NC = Path(__file__).resolve().parents[1] / "2026-12-13-nc-entry"
sys.path.insert(0, str(NC))
from terminal_partitions import COUNT, LIMIT, TRIALS, changes, payload, requests, sha


def audit(weekly, exe):
    meta = json.loads((NC / "evidence/terminal-partitions.json").read_bytes())
    items, _ = requests(weekly / "nc-entry/inputs")
    body = payload(items)
    assert sha(body) == meta["native"]["inputs"]

    def archived(file, stamp):
        raw = (weekly / "nc-terminal-351/levels" / file).read_bytes()
        assert sha(raw) == stamp
        return list(map(json.loads, raw.splitlines()))

    expected = archived("native.jsonl", meta["native"]["outputs"])
    initial, fine = (
        archived(f"other-{factor}.jsonl", meta["fixed"][factor]["outputs"])
        for factor in ("1", "256")
    )
    result = subprocess.run(
        [exe, "--refined"], input=body, stdout=subprocess.PIPE, check=True
    )
    responses = list(map(json.loads, result.stdout.splitlines()))
    assert len(responses) == len(initial) == len(fine) == len(expected) == len(items)
    stats = []
    for group, trial in enumerate(TRIALS):
        peaks = dict.fromkeys(("stress", "pressure", "tangent"), 0.0)
        counts = Counter()
        stopped = []
        above = 0
        for point in range(COUNT):
            i = group * COUNT + point
            row = responses[i]
            assert row["id"] == expected[i]["id"] == items[i]["id"]
            assert row["index"] == initial[i]["index"] == fine[i]["index"] == i
            assert row["point"] == point
            assert all(row[k] == v for k, v in expected[i]["selected"].items())
            if initial[i]["error"]:
                stopped.append(point)
            else:
                above += max(changes(initial[i], fine[i]).values()) > LIMIT
            delta = changes(dict(row, error=None), fine[i])
            for k, v in delta.items():
                assert math.isfinite(v) and 0 <= v <= LIMIT
                peaks[k] = max(peaks[k], v)
            counts[row["update"]["substeps"]] += 1
        assert stopped == [351] and above == 59
        assert responses[group * COUNT + 351]["update"]["substeps"] == 32
        stats.append(
            {
                "trial": trial,
                "stopped_before": stopped,
                "above_before": above,
                "within_after": COUNT,
                "peak_relative_difference": peaks,
                "substeps": counts,
            }
        )
    return stats


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("weekly", type=Path)
    parser.add_argument("exe", type=Path)
    args = parser.parse_args()
    if not __debug__:
        parser.error("enable assertions")
    print(json.dumps(audit(args.weekly, args.exe), indent=2))
