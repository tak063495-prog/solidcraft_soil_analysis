"""Record a timed stop separately from completed and failed solver results."""

import argparse
import json
from datetime import datetime
from pathlib import Path

from audit_level import H9, check_inputs, diagnostic_metadata, sha


def receipt(folder):
    sub, _, files = check_inputs(folder, True)
    log = (folder / "solve.log").read_text(encoding="utf-8-sig").splitlines()
    records = [s for s in log if "xy2-h9" in s and "waiting" not in s]
    if (
        len(records) != 2
        or " begin xy2-h9 pid=" not in records[0]
        or not records[1].endswith(" xy2-h9 incomplete at budget limit")
    ):
        raise ValueError("no unique start and budget stop")
    start, end = [datetime.fromisoformat(row.split()[0]) for row in records]
    if end <= start or (sub / "result.json").exists():
        raise ValueError("expected a timed stop without a result")
    for name in ("validate.log", "solve.err", "solve.log"):
        files[name] = sha(sub / name)
    solver = sha(folder / "soil-fem-3d.exe")
    if solver != "39af7d1bf3f6dc0562641d33718c316793e823f813452e882c99b81afb5220e5":
        raise ValueError("unexpected solver")
    return dict(
        **diagnostic_metadata(H9),
        status="incomplete_at_budget",
        result_available=False,
        full_load_error=None,
        events=records,
        elapsed_seconds=round((end - start).total_seconds(), 3),
        files_sha256=files,
        solver_binary_sha256=solver,
        mesh_validation=(sub / "validate.log").read_text(encoding="utf8").strip(),
    )


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("folder", type=Path)
    cli.add_argument("out", type=Path)
    args = cli.parse_args()
    data = receipt(args.folder.resolve())
    with args.out.open("x", encoding="utf8", newline="\n") as stream:
        json.dump(data, stream, indent=2)
        stream.write("\n")
