"""Create, recheck, independently measure and record seven survey lines."""

import argparse
import json
import sys
from pathlib import Path

from verify import check

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "scripts"))
from stage_profile import generate, review


def run(excavation, wet, examples, output):
    lines = [
        ("lower", excavation, [0, 5, 5], [10, 5, 5], 1),
        ("upper", excavation, [0, 5, 10], [10, 5, 10], None),
        ("bottom", wet, [0, 0.35, 0.5], [1, 0.35, 0.5], 1),
        ("top", wet, [0, 0.35, 0.5], [1, 0.35, 0.5], 2),
        ("wet", examples / "WetCycle", [0, 0.5, 0.5], [1, 0.5, 0.5], 2),
        ("seep", examples / "SeepageReset", [-0.1, 0.46, 1], [1.1, 0.55, 1], None),
        ("diagonal", examples / "Column", [0, 0, 0], [1, 1, 1], None),
    ]
    stats = {}
    output.mkdir(parents=True)
    for name, job, start, end, region in lines:
        folder = output / name
        config = {
            "start": list(map(float, start)),
            "end": list(map(float, end)),
            "region": region,
            "segments": 40,
        }
        generate(job, folder, config)
        generate(job, folder)
        stats[name] = {
            "manifest": review.read(folder / "profile.json"),
            "verified": check(job, folder),
        }
        print(name, stats[name]["verified"], flush=True)
    with (output / "profiles.json").open("x", encoding="utf-8", newline="\n") as f:
        print(json.dumps(stats, indent=2, ensure_ascii=False, allow_nan=False), file=f)


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    for k in ("excavation", "wet", "examples", "output"):
        cli.add_argument(k, type=Path)
    a = cli.parse_args()
    run(a.excavation, a.wet, a.examples, a.output)
