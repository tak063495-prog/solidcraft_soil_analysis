"""Reject damaged and mixed supplementary exports without touching the original job."""

import argparse
import shutil
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "scripts"))
from stage_report import generate, require


def exercise(job, other, out):
    require(
        out.is_relative_to((ROOT / "runs").resolve()) and not out.exists(),
        "use a new test directory under runs/",
    )
    out.mkdir(parents=True)
    require(
        (job / "mcc/stress.json").is_file() and (job / "stress/stress.json").is_file(),
        "MCC and stress required",
    )
    require((other / "stress/stress.json").is_file(), "provide the second verified job")
    generate(job, out / "report.html")
    generate(other, out / "second.html")

    def reject(name, **options):
        output = out / (name + ".html")
        try:
            generate(job, output, **options)
        except (ValueError, KeyError) as exc:
            require(not output.exists(), "failed export left a report")
            print(name, str(exc), flush=True)
        else:
            raise ValueError("unexpected success: " + name)

    reject("cross", stress_dir=other / "stress")
    reject("model", mcc_dir=job / "stress")
    reject("repeat", profiles=[out, out])
    for i, (which, key) in enumerate(
        [("stress", "index.html"), ("mcc", "stress.csv"), ("mcc", "stress.json")]
    ):
        folder = out / f"copy-{i}"
        shutil.copytree(job / which, folder)
        path = folder / key
        if key.endswith(".json"):
            path.write_bytes(b"{}")
        else:
            path.write_bytes(path.read_bytes() + b" ")
        reject(f"changed-{i}", **{which + "_dir": folder})
    generate(job, out / "report.html", check=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for k in ("job", "other", "output"):
        parser.add_argument(k, type=Path)
    args = parser.parse_args()
    exercise(args.job, args.other, args.output.resolve())
