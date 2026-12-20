"""Verify an extracted data bundle. Subprocesses isolate research module imports."""

import argparse
import hashlib
import json
import os
import subprocess
import sys
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

HERE = Path(__file__).resolve().parent


def audit(work, exe=None, workers=1):
    manifest = json.loads((work / "sha256.json").read_bytes())
    actual = {p.relative_to(work).as_posix() for p in work.rglob("*") if p.is_file()}
    if actual != set(manifest) | {"sha256.json"}:
        raise ValueError("wrong file list")
    for key, digest in manifest.items():
        if hashlib.sha256((work / key).read_bytes()).hexdigest() != digest:
            raise ValueError("changed " + key)
    print("Verified", len(manifest), "files", flush=True)
    env = dict(
        os.environ,
        OPENBLAS_NUM_THREADS="1",
        MKL_NUM_THREADS="1",
        OMP_NUM_THREADS="1",
        PYTHONUTF8="1",
    )

    def run(module, *args):
        print("Replay", module, *args, flush=True)
        subprocess.run(
            [sys.executable, HERE / (module + ".py"), work, *args], env=env, check=True
        )

    tasks = [("check_contact",)]
    for depth in (4, 3):
        for side in ("plus", "minus"):
            tasks.append(("probes", work, work, side, str(depth)))
    if exe:
        tasks.extend((name, exe) for name in ("roots", "turning", "after"))
    for side in ("plus", "minus"):
        tasks.append(("whole", side, work))
        tasks.append(("mirror", work, side, "--last", "880", "--rule", "split"))
    with ThreadPoolExecutor(max_workers=workers) as pool:
        futures = [pool.submit(run, *task) for task in tasks]
        for item in futures:
            item.result()
    print(
        "Contact verified.", "Slope verified." if exe else "Slope replay needs --exe."
    )


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("work", type=Path)
    p.add_argument("--exe", type=Path, help="Ordered Rust replay executable")
    p.add_argument("--workers", type=int, default=1)
    args = p.parse_args()
    audit(args.work.resolve(), args.exe.resolve() if args.exe else None, args.workers)
