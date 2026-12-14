"""Independently audit one pinned Griffiths level without claiming a complete series."""

import argparse
import gc
import gzip
import hashlib
import json
import shutil
import sys
import tempfile
from pathlib import Path

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
sys.path.insert(0, str(ROOT / "tools"))
import griffiths_2d as comparison
from griffiths_prism import reflect_upper, split
from prepare_slope_h_series import GEOMETRY, prepare, slope_mesh

REFERENCE = ROOT / "tests/data/griffiths_2d_reference.json"


def sha(path):
    with path.open("rb") as f:
        return hashlib.file_digest(f, "sha256").hexdigest()


def distinct_inputs(folder, level):
    # Regenerate all three cases and compare all declared bytes. Computing just
    # one audit must not admit a different mesh, reference map or reduction.
    manifest = comparison.read(folder / "preparation.json")
    with tempfile.TemporaryDirectory() as d:
        expected = prepare(Path(d) / "expected", 1, REFERENCE)
        if expected != manifest:
            raise ValueError("original Griffiths preparation changed")
    matched = None
    for entry in expected["levels"]:
        for name, digest in entry["files_sha256"].items():
            path = folder / entry["folder"] / name
            if sha(path) != digest:
                raise ValueError(f"prepared file changed: {path}")
        if entry["folder"] == level:
            matched = entry
    if matched is None:
        raise ValueError("not a pinned mesh level")
    return matched


LEVEL = "xy2-ny1"
H9 = "diagnostic-xy2-h9"
AITKEN = "diagnostic-xy2-aitken"
SECANT = "diagnostic-xy1-secant"
DEPTH_X = "diagnostic-xy1-depth-x"
DEPTH_MESH = "448b234137b6f7d79a4a195bd2de3ce10797ab160afb90c884d28d523e01efff"
STRAIGHT = "diagnostic-xy1-two-straight"
MIRROR = "diagnostic-xy1-two-mirror"
PAIRED = "diagnostic-xy1-two-paired"
LAYERS = (STRAIGHT, MIRROR, PAIRED)
PRISMS = {
    DEPTH_X: DEPTH_MESH,
    STRAIGHT: "dbd381decc006c4338db48cae55a0c173211ed925f6a086fe4739d22e15ac52e",
    MIRROR: "197ced5516510023e079b6a8e02740d8f11249fe00cbfbf024a76a95ec755ba3",
    PAIRED: "ceeaf42de67fa25f916d3c70fe78ec72154f6db2af77d7fb6e62f7985395387b",
}
SECANT_R180 = "diagnostic-xy2-h9-secant-r180"
RETAIN_R180 = "diagnostic-xy2-h9-secant-retain-r180"
RETAIN_R300 = "diagnostic-xy2-h9-secant-retain-r300"
RECHECK_R500 = "diagnostic-xy2-h9-secant-recheck-r500"
SWITCH_R300 = "diagnostic-xy2-h9-secant-retain-r300-ilut-after-3"
COMPENSATED_R500 = "diagnostic-xy2-h9-secant-recheck-r500-compensated"


def source_level(variant):
    return "xy1-ny1" if variant == SECANT or variant in PRISMS else LEVEL


def two_layer_files(level):
    """Regenerate mesh, parent map and exact three-depth sampling for this split."""
    if level not in LAYERS:
        raise ValueError("expected a two-layer variant")
    geometry = comparison.read(GEOMETRY)
    if comparison.digest(geometry) != comparison.GEOMETRY_DIGEST:
        raise ValueError("different slope geometry")
    mesh, parents = slope_mesh(geometry, 1, 2)
    if level in (MIRROR, PAIRED):
        mesh = reflect_upper(mesh, pair_quadrature=level == PAIRED)
    mapping = comparison.sample_nodes(mesh, comparison.load_reference(REFERENCE))
    files = {
        name: json.dumps(value, indent=2, allow_nan=False).encode()
        for name, value in (
            ("mesh.json", mesh),
            ("reference-map.json", mapping),
            ("parent-quads.json", parents),
        )
    }
    if (
        len(mesh["nodes"]) != 4305
        or len(parents) != len(mesh["tetrahedra10"])
        or len(parents) != 2400
        or hashlib.sha256(files["mesh.json"]).hexdigest() != PRISMS[level]
    ):
        raise ValueError("changed two-layer split")
    return files


def case_bytes(raw, level):
    if level in (SWITCH_R300, COMPENSATED_R500):
        parent = RETAIN_R300 if level == SWITCH_R300 else RECHECK_R500
        data = json.loads(case_bytes(raw, parent))
        meta = diagnostic_metadata(level)
        options = data["settings"]["linear_solver"]["options"]
        for key in ("ilut", "ilut_after_restarts", "compensate_after_restarts"):
            if key in meta:
                options[key] = meta[key]
        return (json.dumps(data, sort_keys=True, separators=(",", ":")) + "\n").encode()
    if level in (SECANT_R180, RETAIN_R180, RETAIN_R300, RECHECK_R500):
        data = json.loads(case_bytes(raw, H9))
        settings = data["settings"]
        if any(
            key in settings
            for key in (
                "geostatic_secant",
                "geostatic_aitken",
                "geostatic_retain_iterate",
                "geostatic_recheck_step",
            )
        ) or settings.get("linear_solver") != {
            "method": "sparse_gmres_ilu0",
            "options": {
                "restart": 60,
                "maximum_iterations": 3000,
                "pivot_tolerance": 1e-14,
            },
        }:
            raise ValueError("unexpected reference solver")
        settings["geostatic_secant"] = True
        if level in (RETAIN_R180, RETAIN_R300, RECHECK_R500):
            settings["geostatic_retain_iterate"] = True
        if level == RECHECK_R500:
            settings["geostatic_recheck_step"] = True
        settings["linear_solver"]["options"]["restart"] = diagnostic_metadata(level)[
            "gmres_restart"
        ]
        return (json.dumps(data, sort_keys=True, separators=(",", ":")) + "\n").encode()
    if level == H9:
        token = b'"tangent_perturbation": 1e-07'
        if raw.count(token) != 1:
            raise ValueError("unexpected baseline tangent setting")
        return raw.replace(token, b'"tangent_perturbation": 1e-09')
    if level in (AITKEN, SECANT, *PRISMS):
        data = json.loads(raw)
        settings = data["settings"]
        if settings["tangent_perturbation"] != 1e-7 or any(
            key in settings for key in ("geostatic_aitken", "geostatic_secant")
        ):
            raise ValueError("wrong reference controls")
        settings["geostatic_aitken" if level == AITKEN else "geostatic_secant"] = True
        return (json.dumps(data, sort_keys=True, separators=(",", ":")) + "\n").encode()
    if level != LEVEL:
        raise ValueError("unknown slope variant")
    return raw


def check_inputs(folder, h9):
    return checked_variant(folder, H9 if h9 else LEVEL)


def checked_variant(folder, level):
    source = source_level(level)
    base = distinct_inputs(folder, source)
    sub = folder / level
    derived = two_layer_files(level) if level in LAYERS else {}
    if derived:
        base = dict(base, elements=2400, nodes=4305, depth_divisions=2)
    names = (
        "case.json",
        "mesh.json",
        "ground.json",
        "reference-map.json",
        "parent-quads.json",
    )
    for name in names:
        expected = (
            derived[name] if name in derived else (folder / source / name).read_bytes()
        )
        if name == "case.json":
            expected = case_bytes(expected, level)
        elif name == "mesh.json" and level == DEPTH_X:
            expected = json.dumps(
                split(json.loads(expected)), indent=2, allow_nan=False
            ).encode()
            if hashlib.sha256(expected).hexdigest() != DEPTH_MESH:
                raise ValueError("changed diagonal layout")
        if expected != (sub / name).read_bytes():
            raise ValueError("unexpected diagnostic change: " + name)
    return sub, base, {name: sha(sub / name) for name in names}


def select_level(folder, level):
    if diagnostic_metadata(level):
        sub, base, hashes = checked_variant(folder, level)
        return {**base, "folder": sub.name, "files_sha256": hashes}
    return distinct_inputs(folder, level)


def diagnostic_metadata(level):
    if level in LAYERS:
        return {
            **diagnostic_metadata(SECANT),
            "prism_order": {
                STRAIGHT: "two_layer_straight",
                MIRROR: "two_layer_mirror",
                PAIRED: "two_layer_paired",
            }[level],
            "depth_divisions": 2,
        }
    if level == COMPENSATED_R500:
        return {
            **diagnostic_metadata(RECHECK_R500),
            "ilut": {"drop_tolerance": 0.0001, "fill_limit": 400},
            "ilut_after_restarts": 3,
            "compensate_after_restarts": 3,
        }
    if level == SWITCH_R300:
        return {
            **diagnostic_metadata(RETAIN_R300),
            "ilut": {"drop_tolerance": 0.001, "fill_limit": 200},
            "ilut_after_restarts": 3,
        }
    if level == RECHECK_R500:
        return {
            **diagnostic_metadata(RETAIN_R180),
            "geostatic_recheck_step": True,
            "gmres_restart": 500,
        }
    if level == RETAIN_R300:
        return {**diagnostic_metadata(RETAIN_R180), "gmres_restart": 300}
    if level == RETAIN_R180:
        return {**diagnostic_metadata(SECANT_R180), "geostatic_retain_iterate": True}
    if level == SECANT_R180:
        return {
            "original_level": False,
            "source_level": LEVEL,
            "tangent_perturbation": 1e-9,
            "geostatic_secant": True,
            "gmres_restart": 180,
        }
    if level == DEPTH_X:
        return {**diagnostic_metadata(SECANT), "prism_order": "x_then_z"}
    if level == SECANT:
        return {
            "original_level": False,
            "source_level": source_level(level),
            "tangent_perturbation": 1e-7,
            "geostatic_secant": True,
        }
    if level == AITKEN:
        return {
            "original_level": False,
            "source_level": LEVEL,
            "tangent_perturbation": 1e-7,
            "geostatic_aitken": True,
        }
    if level == H9:
        return {
            "original_level": False,
            "source_level": LEVEL,
            "tangent_perturbation": 1e-9,
        }
    return {}


def prepare_verifier_case(directory, expected):
    # verify_stage_package expects stages.json. Managed variants only carry
    # case.json, and the base level's stages.json does not contain the opt-in.
    case = directory / "case.json"
    alias = directory / "stages.json"
    if sha(case) != expected:
        raise ValueError("case changed before verification")
    if not alias.exists():
        with alias.open("xb") as stream:
            stream.write(case.read_bytes())
    if sha(alias) != expected:
        raise ValueError("verifier stage input differs from case")


def summarize(folder, level, solver, out):
    if not __debug__:
        raise ValueError("mechanics verification requires Python assertions")
    if out.exists():
        raise FileExistsError(out)
    reference = comparison.load_reference(REFERENCE)
    selected = select_level(folder, level)
    sub = folder / level
    binary = sha(solver)
    inputs = {
        name: sha(sub / name) for name in (*selected["files_sha256"], "result.json")
    }
    mesh, ground, case, run = [
        comparison.read(sub / (name + ".json"))
        for name in ("mesh", "ground", "case", "result")
    ]
    u = comparison.validate_run(run, mesh, ground, case, binary)
    mapping = comparison.read(sub / "reference-map.json")
    if mapping != comparison.sample_nodes(mesh, reference):
        raise ValueError("sample map changed")
    fields = {depth: u[ix][:, [0, 2]] for depth, ix in mapping.items()}
    summary = comparison.displacement_metrics(reference["displacement_xz_m"], fields)
    geo = run["geostatic"]
    decisions = [row["accepted"] for row in geo["attempts"]]
    physical = {
        "final_relative_physical_force_residual": geo[
            "final_relative_physical_force_residual"
        ],
        "maximum_absolute_engineering_strain_from_seed": geo[
            "maximum_absolute_engineering_strain_from_seed"
        ],
        "maximum_normalized_yield": run["frames"][0]["maximum_normalized_yield"],
        "accepted": decisions.count(True),
        "rejected": decisions.count(False),
    }
    del run, geo
    gc.collect()
    # Run export and raw integration point / force checks in a private copy to
    # preserve the full series comparator's exclusive log and inputs.
    with tempfile.TemporaryDirectory() as d:
        tmp = Path(d)
        for name, expected in inputs.items():
            shutil.copyfile(sub / name, tmp / name)
            if sha(tmp / name) != expected:
                raise ValueError("source changed during private copy")
        prepare_verifier_case(tmp, inputs["case.json"])
        comparison.independent_audit(tmp, solver)
        if sha(tmp / "stages.json") != inputs["case.json"]:
            raise ValueError("stage input changed during independent verification")
        log = (tmp / "griffiths-independent-audit.log").read_bytes()
        if any(sha(tmp / name) != h for name, h in inputs.items()):
            raise ValueError("audit modified an input")
    if select_level(folder, level) != selected:
        raise ValueError("selection changed during audit")
    comparison.load_reference(REFERENCE)
    if sha(solver) != binary or any(sha(sub / name) != h for name, h in inputs.items()):
        raise ValueError("solver, input or result changed during audit")
    result = dict(
        schema="griffiths-level-diagnostic/1",
        **comparison.base_report(REFERENCE),
        folder=level,
        **diagnostic_metadata(level),
        elements=selected["elements"],
        nodes=selected["nodes"],
        reduction=reference["material_reduction_factor"],
        solver_binary_sha256=binary,
        files_sha256=inputs,
        **summary,
        **physical,
        independent_audit_passed=True,
        complete_series_evaluated=False,
        continuum_verdict="indeterminate",
    )
    out.mkdir(parents=True, exist_ok=False)
    (out / "audit.log").write_bytes(log)
    result["audit_sha256"] = sha(out / "audit.log")
    samples = out / "samples.json.gz"
    with (
        samples.open("xb") as f,
        gzip.GzipFile(fileobj=f, mode="wb", mtime=0) as archive,
    ):
        archive.write(
            json.dumps(
                {k: v.tolist() for k, v in fields.items()},
                separators=(",", ":"),
                allow_nan=False,
            ).encode()
        )
    result["samples_sha256"] = sha(samples)
    with (out / "level.json").open("x", encoding="utf8", newline="\n") as f:
        print(json.dumps(result, indent=2, allow_nan=False), file=f)
    return result


if __name__ == "__main__":
    cli = argparse.ArgumentParser()
    cli.add_argument("series", type=Path)
    cli.add_argument(
        "level",
        choices=(
            "xy1-ny1",
            LEVEL,
            "xy4-ny1",
            H9,
            AITKEN,
            SECANT,
            SECANT_R180,
            RETAIN_R180,
            RETAIN_R300,
            RECHECK_R500,
            SWITCH_R300,
            COMPENSATED_R500,
        ),
    )
    cli.add_argument("solver", type=Path)
    cli.add_argument("output", type=Path)
    args = cli.parse_args()
    row = summarize(args.series, args.level, args.solver.resolve(), args.output)
    print(
        row["folder"],
        row["five_percent_verdict"],
        row["displacement_sample_relative_L2_per_depth"],
    )
    raise SystemExit(0 if row["five_percent_verdict"] == "pass" else 1)
