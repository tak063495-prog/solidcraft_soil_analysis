"""Run the beta validation suites in isolated processes to avoid module name collisions."""

import os
import subprocess
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent.parent

CONTACT = (
    "duffy_history",
    "projected_bound",
    "transport_response",
    "slip_radial",
    "sliding_transport",
    "continuation",
    "branch_integral",
    "paired_residual",
    "selective_integral",
    "chain_depth",
    "chain_detail",
    "chain_view",
    "direction_steps",
    "direction_bound",
    "fast_chain",
    "patch_response",
    "refined_841",
    "slip_chain",
)
FOLDERS = (
    "2026-12-16-convergence",
    "2026-12-16-refinement",
    "2026-12-16-completion",
    "2026-12-16-accuracy",
    "2026-12-16-continued",
    "2026-12-16-extension",
    "2026-12-17-advance",
    "2026-12-17-continuation",
    "2026-12-17-beta",
    "2026-12-17-rc",
    "2026-12-17-rc2",
    "2026-12-17-rc3",
    "2026-12-20-rc4",
    "2026-12-20-rc5",
    "2026-12-20-rc6",
    "2026-12-20-rc7",
    "2026-12-20-rc8",
    "2026-12-20-rc9",
    "2026-12-20-rc10",
    "2026-12-20-rc11",
    "2026-12-20-rc12",
    HERE.name,
)


def suites():
    for label in CONTACT:
        yield label, "interim/2026-12-12-contact-trace", f"test_{label}.py"
    for name in FOLDERS:
        yield name, "interim/" + name, "test*.py"
    yield "trial", "tests", "test_trial*.py"


def run():
    import re

    failed = []
    total = count = 0
    env = dict(
        os.environ,
        OPENBLAS_NUM_THREADS="1",
        OMP_NUM_THREADS="1",
        MKL_NUM_THREADS="1",
        PYTHONUTF8="1",
    )
    for label, folder, pattern in suites():
        count += 1
        result = subprocess.run(
            [sys.executable, "-m", "unittest", "discover", "-s", folder, "-p", pattern],
            check=False,
            capture_output=True,
            text=True,
            cwd=ROOT,
            env=env,
            encoding="utf8",
            errors="replace",
        )
        size = re.search(r"^Ran (\d+) tests? in ", result.stderr, re.MULTILINE)
        if result.returncode or not size or not int(size[1]):
            failed.append(label)
            print(label, result.stdout, result.stderr, flush=True)
        else:
            total += int(size[1])
            print(label, size[1], flush=True)
    if failed:
        raise SystemExit("Failed suites: " + ", ".join(failed))
    print(f"{count} suites, {total} tests")


if __name__ == "__main__":
    run()
