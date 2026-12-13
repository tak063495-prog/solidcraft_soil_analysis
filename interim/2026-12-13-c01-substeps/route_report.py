"""Export measured C-01 histories and convergence evidence to one offline HTML file."""

import argparse
import base64
import json
from pathlib import Path

import numpy as np
from assess import GRID, STAGES
from boundary_report import LABELS, STAGE_NAMES, extract
from current_audit import replay
from export_cases import HERE, LEVELS, PATHS, bundle, require
from fixed_transfer import folder, location
from mid_reclosure import folder as midpoint
from reaction import phases
from uniform import MESH, read, sha

TEMPLATE = HERE / "route-report.template.html"
PAGE = HERE / "route-report.html"
HASHES = {
    "opening-80": "1e712bb626712bfe609ee8af572a26d8f006d440a2b3817245ad51e485f88070",
    "opening-90": "f9eb39ea26a1f3da05e03ff6eef956c47c8e6cfe51ebdeae6e9e73009aaeb5fd",
    "original": "04547c25bd816f5a790ce423d4cd51cf9fb782ded28c0b5ec107eb58138c474d",
    "alternate": "6fcbfac8f996d930703a8717ecd310ff70360ef79f794d462a7df1166c96624b",
}
NAMES = ("80%", "90%", "100% 元経路", "100% 別経路")
COUNT = len(STAGES) * GRID


def source(work, route, n):
    if route == "opening-80":
        return midpoint(work, n)
    if route == "opening-90":
        return location(work, n)
    return folder(work, route, n)


def measured(h, case, top):
    def field(name):
        x = h.grid(name, GRID)
        require(np.isfinite(x).all(), "nonfinite " + name)
        return x

    require([s["name"] for s in case["stages"]] == list(STAGES[1:]), "different loads")
    factor = [0.0, 0.0] + [s["target_factor"] for s in case["stages"]]
    load = np.interp(np.arange(1, COUNT + 1) / GRID, np.arange(len(factor)), factor)
    u = field("u")[:, top, :]
    reaction = field("reaction")[:, top, :].sum(axis=1)
    require(
        u.shape == (COUNT, 9, 3)
        and (u == load[:, None, None] * np.array([0.02, 0.012, 0.012])).all(),
        "prescribed displacement mismatch",
    )
    slip = field("accumulated")
    status = field("contact_status")
    gap = field("gap")
    require(
        status.shape == slip.shape == gap.shape == (COUNT, 32)
        and np.isin(status, [0, 1, 2]).all(),
        "unexpected contact states",
    )
    require(
        np.all(slip >= 0) and np.all(np.diff(slip, axis=0) >= 0),
        "nonmonotonic accumulated slip",
    )
    signals = np.column_stack(
        (
            u[:, 0, 0] * 1000,
            u[:, 0, 2] * 1000,
            reaction,
            gap.max(axis=1) * 1000,
            slip.max(axis=1) * 1000,
        )
    )
    counts = np.column_stack([(status == s).sum(axis=1) for s in range(3)])
    require(signals.shape == (COUNT, 7) and np.isfinite(signals).all(), "bad history")
    k = STAGES.index("recontact") * GRID
    closure = status[k - 1 : k + GRID]
    return signals, counts, closure


def encode(array, dtype):
    return base64.b64encode(array.astype(dtype).tobytes()).decode("ascii")


def payload(work):
    inputs = bundle()
    top = read(MESH)["node_sets"]["top"]
    routes = []
    previous = {}
    for (route, (name, targets)), title in zip(PATHS.items(), NAMES, strict=True):
        file = HERE / name
        require(sha(file) == HASHES[route], "different measurement report")
        report = read(file)
        metrics = extract(report)
        levels = []
        closures = []
        for n in LEVELS:
            place = source(work, route, n)
            input_name = f"{route}-n{n}.json"
            raw = inputs[input_name]
            require(
                (place / "input.json").read_bytes() == raw, "different measured case"
            )
            entry = report["levels"][str(n)]
            signals, counts, closing = measured(
                replay(place, entry), json.loads(raw), top
            )
            closures.append(closing)
            if route == "original":
                previous[n] = (signals, counts)
            if route == "alternate":
                for current, prior in zip((signals, counts), previous[n], strict=True):
                    require(
                        np.array_equal(current[: 4 * GRID], prior[: 4 * GRID]),
                        "different common loading",
                    )
            levels.append(
                {
                    "n": n,
                    "file": input_name,
                    "input": raw.decode(),
                    "sha": entry["input_sha256"],
                    "signals": encode(signals, "<f8"),
                    "counts": encode(counts, "u1"),
                }
            )
        routes.append(
            {
                "name": title,
                "id": route,
                "targets": targets,
                "levels": levels,
                "closing": phases(np.stack(closures)),
                "report": name,
                "reportSha": sha(file),
                **metrics,
            }
        )
    return {
        "routes": routes,
        "grid": GRID,
        "stages": [STAGE_NAMES[s] for s in STAGES],
        "keys": STAGES,
        "fields": LABELS,
        "cases": inputs["cases.csv"].decode(),
    }


def render(data):
    template = TEMPLATE.read_text(encoding="utf8")
    require(template.count("@@PAYLOAD@@") == 1, "missing data placeholder")
    encoded = json.dumps(
        data, ensure_ascii=False, allow_nan=False, separators=(",", ":")
    )
    return template.replace("@@PAYLOAD@@", encoded.replace("<", "\\u003c")).encode(
        "utf8"
    )


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("work", type=Path)
    cli.add_argument("--output", type=Path, default=PAGE)
    cli.add_argument("--check", action="store_true")
    args = cli.parse_args()
    raw = render(payload(args.work))
    if not args.check:
        with args.output.open("xb") as stream:
            stream.write(raw)
    require(args.output.read_bytes() == raw, "changed page")
    print(len(PATHS) * len(LEVELS) * COUNT, "verified rows")
