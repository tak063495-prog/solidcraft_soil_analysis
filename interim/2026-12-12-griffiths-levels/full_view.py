"""Build an offline view from checked full-width fields, never from partial progress."""

import argparse
import json
from pathlib import Path
from tempfile import TemporaryDirectory

from audit_level import HERE, sha
from audit_managed import require
from capture_depth import FULL_MESH
from fine_check import positions
from fine_half import geometry
from fine_history import PAGE as HALF_PAGE
from fine_history import embedded, pack, unpack
from full_check import load_field, measures
from retain import check_stages
from secant_path import read

PAGE = HERE / "full-view.html"
TEMPLATE = HERE / "full-view.template.html"


def verify_record(d, expected, previous=None):
    state = d["full"]
    rec = state["source"]
    gen = rec["generation"]
    require(
        d["mesh_sha256"] == FULL_MESH
        and d["independent_full_width_solve"] is True
        and d["benchmark_verdict"] is None
        and state["measured"]["force_passed"] is True
        and 0 <= state["measured"]["relative_force"] <= 1e-8
        and abs(state["measured"]["vertical_kn"] + 4400 * state["progress"]) < 1e-7
        and state["progress"] == state["accepted"][-1]
        and 0 < state["progress"] <= 1,
        "wrong full-width record",
    )
    if expected == "end":
        require(gen in ("final", "stopped"), "not a terminal record")
    else:
        require(
            type(gen) is int
            and gen == expected
            and rec["job_id"] == d["job_id"]
            and len(state["accepted"]) == 8 * gen,
            "wrong recovery series",
        )
    if gen == "final":
        require(state["progress"] == 1, "missing full gravity")
        check_stages(d["verification"], 9600)
    else:
        require(
            d["verification"] is None and d["full_displacement_metrics"] is None,
            "premature score",
        )
    if previous is not None:
        old = previous["full"]
        require(
            d["job_id"] == previous["job_id"]
            and (
                state["progress"] > old["progress"]
                or (gen == "stopped" and state["progress"] == old["progress"])
            )
            and all(
                state[k][: len(old[k])] == old[k] for k in ("accepted", "rejected")
            ),
            "discontinuous load history",
        )


def build(through, terminal=False):
    require(__debug__ and type(through) is int and through >= 1, "snapshots required")
    mesh = geometry()[1]
    half = embedded(HALF_PAGE)
    _, grid, _, _ = positions(mesh)
    frames = []
    previous = None
    for i in [*range(1, through + 1), *(["end"] if terminal else [])]:
        path = HERE / f"fine-full-{i}.json"
        d = read(path)
        verify_record(d, i, previous)
        state = d["full"]
        u = load_field(path, d)
        compare = measures(mesh, state, half, u, d["verification"] is not None)
        require(
            all(d[k] == v for k, v in compare.items()),
            "changed full-width field or scores",
        )
        matched = d["at_same_load"]
        other = None
        if matched is not None:
            (row,) = [f for f in half["frames"] if f["progress"] == state["progress"]]
            other = pack(unpack(row, "displacement_m"))
        frames.append(
            {
                "source": state["source"]["generation"],
                "audit": sha(path),
                "gravity": state["progress"],
                "accepted": len(state["accepted"]),
                "rejected": len(state["rejected"]),
                "residual": state["measured"]["relative_force"],
                "metrics": d["full_displacement_metrics"],
                "field": pack(u[grid][:, :, [0, 2]]),
                "half": other,
                "same_steps": matched["same_steps"] if matched else None,
            }
        )
        previous = d
    return {"xz": half["xz"], "reference": half["reference"], "frames": frames}


def render(data):
    text = TEMPLATE.read_text(encoding="utf8")
    require(text.count("@@DATA@@") == 1, "bad full-view template")
    payload = json.dumps(data, separators=(",", ":"), allow_nan=False)
    require("<" not in payload, "unsafe payload")
    return text.replace("@@DATA@@", payload).encode()


def extend(path, data):
    """Replace only an unchanged, shorter copy of this run and template."""
    require(not path.is_symlink(), "report link")
    old = path.read_bytes()
    begin = b'<script type="application/json" id="dataset">'
    require(old.count(begin) == 1, "different report")
    n = len(json.loads(old.split(begin)[1].split(b"</script>", 1)[0])["frames"])
    require(
        0 < n < len(data["frames"])
        and render({**data, "frames": data["frames"][:n]}) == old,
        "different history prefix",
    )
    with TemporaryDirectory(dir=path.parent) as temp:
        pending = Path(temp) / "full-view.html"
        raw = render(data)
        pending.write_bytes(raw)
        require(
            pending.read_bytes() == raw and path.read_bytes() == old, "report changed"
        )
        pending.replace(path)


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--through", type=int, required=True)
    cli.add_argument("--terminal", action="store_true")
    cli.add_argument("--output", type=Path, default=PAGE)
    action = cli.add_mutually_exclusive_group()
    action.add_argument("--check", action="store_true")
    action.add_argument("--extend", action="store_true")
    args = cli.parse_args()
    data = build(args.through, args.terminal)
    if args.check:
        require(args.output.read_bytes() == render(data), "different full-width view")
    elif args.extend:
        extend(args.output, data)
    else:
        with args.output.open("xb") as stream:
            stream.write(render(data))
    print(len(data["frames"]), "full-width states checked")
