"""Build an offline view from checked full-width fields, never from partial progress."""

import argparse
import json
import math
from pathlib import Path
from tempfile import TemporaryDirectory

from audit_level import HERE, sha
from audit_managed import require
from fine_check import positions
from fine_half import geometry
from fine_history import PAGE as HALF_PAGE
from fine_history import embedded, pack, unpack
from full_check import load_field, measures, verify_record
from full_envelope import assess, selective_report, setup
from secant_path import read

PAGE = HERE / "full-view.html"
TEMPLATE = HERE / "full-view.template.html"


def material_record(report, audit_hash, audit, half):
    """Bind the pointwise comparison to the displacement and volume integrals."""
    pair = audit["at_same_load"]
    m = report["against_reflection"]
    stats = audit["materials"]["full"]
    require(
        pair is not None
        and report["full_audit_sha256"] == audit_hash
        and report["half_audit_sha256"]
        == half["audit_sha256"]
        == pair["half_audit_sha256"]
        and report["gravity"] == audit["full"]["progress"] == half["progress"]
        and report["same_steps"] is pair["same_steps"]
        and report["integration_points"] == 259200
        and report["benchmark_verdict"] is None
        and 0 <= m["return_mismatches"] <= 259200
        and 0 <= report["mirror_in_full"]["return_mismatches"] <= 129600
        and 0 <= m["positive_only_full"] <= stats["positive"]
        and 0 <= m["positive_only_reflected"] <= 2 * half["stats"]["positive"]
        and m["positive_only_full"] - m["positive_only_reflected"]
        == stats["positive"] - 2 * half["stats"]["positive"]
        and math.isclose(
            m["max_displacement_mm"],
            pair["maximum"]["mm"],
            rel_tol=1e-12,
            abs_tol=1e-22,
        )
        and math.isclose(
            m["work_signed_difference_kn_m"],
            stats["work_kn_m"] - 2 * half["stats"]["work_kn_m"],
            rel_tol=1e-11,
            abs_tol=1e-13,
        )
        and 0
        <= abs(m["work_signed_difference_kn_m"])
        <= m["work_absolute_difference_kn_m"] + 1e-15,
        "inconsistent material comparison",
    )
    stress = m["peaks"]["s"]
    require(
        0 <= stress["component_index"] < 6
        and abs(stress["full"] - stress["reflected"])
        == stress["absolute_difference"]
        == m["max_stress_component_kpa"],
        "different stress peak",
    )
    return report


def build(through, terminal=False):
    require(__debug__ and type(through) is int and through >= 1, "snapshots required")
    mesh = geometry()[1]
    model = setup()
    half = embedded(HALF_PAGE)
    _, grid, _, _ = positions(mesh)
    frames = []
    previous = None
    for i in [*range(1, through + 1), *(["end"] if terminal else [])]:
        path = HERE / f"fine-full-{i}.json"
        d = read(path)
        verify_record(d, i, previous)
        state = d["full"]
        bounds_path = path.with_suffix(".bounds.json")
        bounds = read(bounds_path)
        extra = {}
        selective = path.with_suffix(".selective.json")
        if selective.is_file():
            # This also verifies the original enclosure from the stored field.
            report = selective_report(path, model)
            require(
                report == read(selective)
                and report["bounds_sha256"] == sha(bounds_path),
                "changed selective bound",
            )
            extra["selective"] = {**report, "audit": sha(selective)}
        else:
            require(bounds == assess(path, model), "changed interior bound")
        u = load_field(path, d)
        compare = measures(mesh, state, half, u, d["verification"] is not None)
        require(
            all(d[k] == v for k, v in compare.items()),
            "changed full-width field or scores",
        )
        matched = d["at_same_load"]
        other = None
        material = path.with_suffix(".material.json")
        require(not material.exists() or matched is not None, "unmatched material")
        if matched is not None:
            (row,) = [f for f in half["frames"] if f["progress"] == state["progress"]]
            other = pack(unpack(row, "displacement_m"))
            if material.is_file():
                extra["material"] = {
                    **material_record(read(material), sha(path), d, row),
                    "audit": sha(material),
                }
        frames.append(
            {
                "source": state["source"]["generation"],
                "audit": sha(path),
                "gravity": state["progress"],
                "accepted": len(state["accepted"]),
                "rejected": len(state["rejected"]),
                "residual": state["measured"]["relative_force"],
                "metrics": d["full_displacement_metrics"],
                "peak": bounds["peak"],
                "bound_audit": sha(bounds_path),
                **extra,
                "plastic": d["materials"]["full"]["volume_fraction"],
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
