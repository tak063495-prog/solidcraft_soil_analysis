"""Test additional sweeps on the two failed wider attempts, without advancing the slope."""

import argparse
import json
import shutil
import subprocess
from pathlib import Path

import numpy as np
from column_probe import inject
from column_relax import PROGRAM
from compare import require
from experiment import ROOT, replay
from late_linear import read_system
from recheck_audit import write
from third_path_audit import check_vector

PROBES = (16, 27)
MODES = ("same", "weighted")
LIMIT = 1e-10


def source(mode):
    require(mode in MODES, "unknown objective")
    text = inject(PROGRAM.read_text(encoding="utf8"), "in 1..=4", "in 1..=8")
    if mode == "weighted":
        text = inject(
            text, "+ ordinary[i] * ordinary[i]", "+ 4. * ordinary[i] * ordinary[i]"
        )
        text = inject(text, "score += u * u", "score += 4. * u * u")
        text = inject(
            text,
            "before.next_up(),",
            """before.next_up(),
                before.next_down().next_down(),
                before.next_up().next_up(),""",
        )
    return text.encode()


def guarded(d, c, old, old_c):
    return bool(0 <= d < old and 0 <= c < old_c and max(d, c) <= LIMIT)


def check_stop(work):
    if (work / "stop").exists():
        raise InterruptedError("stopped between sweeps")


def run(original, work):
    require(
        work.is_relative_to((ROOT / "runs").resolve())
        and not work.is_relative_to(original)
        and not work.exists(),
        "expected fresh run folder",
    )
    work.mkdir()
    for mode in MODES:
        parent = work / mode
        parent.mkdir()
        src = parent / "candidate.rs"
        src.write_bytes(source(mode))
        exe = parent / "run.exe"
        subprocess.run(["rustc", "--edition=2024", "-O", src, "-o", exe], check=True)
        for index in PROBES:
            check_stop(work)
            dst = parent / str(index)
            dst.mkdir()
            for old, new in (("system", "system"), ("final", "candidate")):
                shutil.copyfile(
                    original / f"probe-{index}-{old}.bin", dst / f"{new}.bin"
                )
            with (dst / "summary.csv").open("xb") as f:
                subprocess.run([exe], cwd=dst, stdout=f, check=True)
            print(
                mode,
                index,
                (dst / "summary.csv").read_text().splitlines()[-1],
                flush=True,
            )


def verify(original, work, index):
    prefixes = [
        x
        for x in (original / "probes.csv").read_bytes().splitlines()
        if x.startswith(f"{index},".encode())
    ]
    require(len(prefixes) == 1, "missing intervention")
    _, x, y, u, v, flag, *_ = prefixes[0].split(b",")
    old, old_c, new, new_c = map(float, (x, y, u, v))
    require(
        flag == b"false" and not guarded(new, new_c, old, old_c), "selected correction"
    )
    path = original / f"probe-{index}-system.bin"
    initial = original / f"probe-{index}-initial.bin"
    after = original / f"probe-{index}-final.bin"
    a, b = read_system(path.read_bytes())
    start = check_vector(a, b, np.fromfile(initial, dtype="<f8"), old, old_c)
    base = np.fromfile(after, dtype="<f8")
    end = check_vector(a, b, base, new, new_c)
    result = {"matrix_rhs_sha256": replay.sha(path), "initial": start, "after_4": end}
    for mode in MODES:
        check_stop(work)
        parent = work / mode
        folder = parent / str(index)
        src = parent / "candidate.rs"
        require(
            src.read_bytes() == source(mode)
            and replay.sha(folder / "system.bin") == replay.sha(path)
            and replay.sha(folder / "candidate.bin") == replay.sha(after),
            "unbound data",
        )
        raw = (folder / "summary.csv").read_bytes()
        lines = raw.splitlines()
        require(len(lines) == 9 and raw.endswith(b"\n"), "incomplete sweeps")
        previous = base
        samples = []
        for step, line in enumerate(lines):
            i, count, d, c = line.split(b",")
            z = np.fromfile(folder / f"sweep-{step}.bin", dtype="<f8") if step else base
            require(
                step == int(i)
                and z.shape == b.shape
                and np.isfinite(z).all()
                and int(count) == np.count_nonzero(z != previous),
                "inconsistent change",
            )
            if step == 0:
                require(
                    np.isclose(float(d), new, atol=0, rtol=1e-12)
                    and np.isclose(float(c), new_c, atol=0, rtol=1e-12),
                    "wrong start",
                )
            if step in (4, 8):
                stats = check_vector(a, b, z, float(d), float(c))
                ok = guarded(float(d), float(c), old, old_c)
                if ok:
                    require(
                        stats["within_1e-10"]
                        and stats["double_ratio"] <= LIMIT
                        and stats["upper_1e-18"] < start["lower_1e-18"],
                        "independent guard",
                    )
                samples.append(
                    {"sweeps": step + 4, "accepted_linear_only": ok, **stats}
                )
            previous = z
        result[mode] = {
            "source": replay.sha(src),
            "binary": replay.sha(parent / "run.exe"),
            "trace": replay.sha(folder / "summary.csv"),
            "samples": samples,
        }
    return result


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    for key in ("original", "work", "output"):
        cli.add_argument(key, type=Path)
    cli.add_argument("--check", action="store_true")
    args = cli.parse_args()
    original = args.original.resolve()
    work = args.work.resolve()
    if not args.check:
        run(original, work)
    data = {str(i): verify(original, work, i) for i in PROBES}
    write(
        args.output,
        (json.dumps(data, indent=2, allow_nan=False) + "\n").encode(),
        args.check,
    )
    for i, record in data.items():
        for mode in MODES:
            print(
                i,
                mode,
                [
                    (s["double_ratio"], s["accepted_linear_only"])
                    for s in record[mode]["samples"]
                ],
            )
