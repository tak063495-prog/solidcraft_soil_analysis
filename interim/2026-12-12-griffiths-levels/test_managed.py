import hashlib
import json
import shutil
import tempfile
import unittest
from pathlib import Path

from audit_level import (
    AITKEN,
    COMPENSATED_R500,
    DEPTH_MESH,
    DEPTH_X,
    H9,
    HERE,
    LAYERS,
    LEVEL,
    MIRROR,
    PAIRED,
    PRISMS,
    RECHECK_R500,
    REFERENCE,
    RETAIN_R180,
    RETAIN_R300,
    SECANT,
    SECANT_R180,
    SWITCH_R300,
    case_bytes,
    diagnostic_metadata,
    prepare,
    prepare_verifier_case,
    select_level,
    sha,
    two_layer_files,
)
from audit_managed import INPUTS, SOLVER, audit, original, stage_inputs, terminal
from capture_depth import capture
from griffiths_prism import split
from retain import check_diagnostic_tag


def fixture(root, source, variant=AITKEN):
    job = root / "staged"
    (job / "inputs").mkdir(parents=True)
    (job / "solver").mkdir()
    (job / SOLVER).write_bytes(b"non-executable fixture")
    for name in INPUTS:
        shutil.copyfile(source / name, job / "inputs" / name)
    if variant == DEPTH_X:
        path = job / "inputs/mesh.json"
        path.write_bytes(
            json.dumps(split(json.loads(path.read_bytes())), indent=2).encode()
        )
    if variant in LAYERS:
        (job / "inputs/mesh.json").write_bytes(two_layer_files(variant)["mesh.json"])
    case = job / "inputs/case.json"
    case.write_bytes(case_bytes(case.read_bytes(), variant))
    binding = {
        "identity": {"solver_binary_sha256": sha(job / SOLVER)},
        "files_sha256": {
            name: sha(job / name) for name in [SOLVER, *("inputs/" + k for k in INPUTS)]
        },
        "parent_job_id": None,
        "checkpoint_interval": 8,
    }
    raw = json.dumps(binding, separators=(",", ":")).encode()
    key = hashlib.sha256(raw).hexdigest()
    for name, schema, extra in (
        ("job", "soil-fem-stages-job/1", {"binding": binding}),
        ("status", "soil-fem-stages-job-status/1", {"state": "running"}),
    ):
        (job / f"{name}.json").write_text(
            json.dumps({"schema": schema, "job_id": key, **extra}), encoding="utf8"
        )
    return job


class SlopeVariants(unittest.TestCase):
    def test_archive_checks_existing_checkpoint_and_layer_order(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp).resolve()
            prepare(root / "base", 1, REFERENCE)
            job = fixture(root, root / "base" / "xy1-ny1", PAIRED)
            manifest = json.loads((job / "job.json").read_bytes())
            pin = {
                "order": "two_layer_paired",
                "nodes": 4305,
                "elements": 2400,
                "files_sha256": manifest["binding"]["files_sha256"],
                "binding_sha256": sha(job / "job.json"),
                "job_id": manifest["job_id"],
            }
            receipt = root / "staged-input.json"
            receipt.write_bytes(json.dumps(pin).encode())
            self.assertEqual(capture(job), ("running", 0))
            out = root / "staged-snapshots" / "generation-1"
            out.mkdir(parents=True)
            rec = {
                "generation": 1,
                "job_id": pin["job_id"],
                "schema": "soil-fem-stages-recovery/1",
                "checkpoint": "recovery-checkpoint-1.json",
                "checkpoint_sha256": "0" * 64,
            }
            (job / "recovery.json").write_bytes(json.dumps(rec).encode())
            for name in ("job.json", "recovery.json"):
                shutil.copyfile(job / name, out / name)
            (out / rec["checkpoint"]).write_bytes(b"broken")
            with self.assertRaisesRegex(ValueError, "digest mismatch"):
                capture(job)
            receipt.write_bytes(
                json.dumps(pin | {"order": "two_layer_mirror"}).encode()
            )
            with self.assertRaisesRegex(ValueError, "wrong two-layer"):
                capture(job)

    def test_two_layer_jobs_regenerate_every_dependent_map(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp).resolve()
            prepare(root / "base", 1, REFERENCE)
            base = root / "base" / "xy1-ny1"
            old = json.loads((base / "parent-quads.json").read_bytes())
            for variant in LAYERS:
                work = root / variant
                job = fixture(work, base, variant)
                receipt, _ = stage_inputs(job, work / "checked")
                self.assertEqual(receipt["folder"], variant)
                self.assertFalse(receipt["original_level"])
                self.assertEqual(receipt["files_sha256"]["mesh.json"], PRISMS[variant])
                self.assertEqual(
                    receipt["prism_order"],
                    {MIRROR: "two_layer_mirror", PAIRED: "two_layer_paired"}.get(
                        variant, "two_layer_straight"
                    ),
                )
                check_diagnostic_tag(receipt)
                folder = work / "checked" / variant
                mesh = json.loads((folder / "mesh.json").read_bytes())
                self.assertEqual(
                    json.loads((folder / "parent-quads.json").read_bytes()), old + old
                )
                mapping = json.loads((folder / "reference-map.json").read_bytes())
                for depth in ("0.0", "0.5", "1.0"):
                    self.assertEqual(len(set(mapping[depth])), 661)
                    self.assertEqual(
                        {mesh["nodes"][i][1] for i in mapping[depth]}, {float(depth)}
                    )
                for change in (
                    {"elements": 1200},
                    {"nodes": 2583},
                    {"folder": SECANT},
                    {"prism_order": "x_then_z"},
                    {"depth_divisions": 1},
                    {"depth_divisions": 2.0},
                    {"files_sha256": {"mesh.json": DEPTH_MESH}},
                ):
                    with self.assertRaises(ValueError):
                        check_diagnostic_tag(receipt | change)
                shutil.copyfile(
                    base / "reference-map.json", folder / "reference-map.json"
                )
                with self.assertRaisesRegex(ValueError, "reference-map"):
                    select_level(work / "checked", variant)

    def test_depth_split_keeps_the_secant_case_and_an_independent_label(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp).resolve()
            prepare(root / "base", 1, REFERENCE)
            base = root / "base" / "xy1-ny1"
            job = fixture(root, base, DEPTH_X)
            receipt, status = stage_inputs(job, root / "checked")
            self.assertEqual(status["state"], "running")
            self.assertEqual(receipt["folder"], DEPTH_X)
            self.assertEqual(receipt["prism_order"], "x_then_z")
            self.assertEqual(receipt["files_sha256"]["mesh.json"], DEPTH_MESH)
            self.assertEqual(
                (job / "inputs/case.json").read_bytes(),
                case_bytes((base / "case.json").read_bytes(), SECANT),
            )
            for name in ("ground.json", "parent-quads.json", "reference-map.json"):
                self.assertEqual(receipt["files_sha256"][name], sha(base / name))
            check_diagnostic_tag(receipt)
            for changes in (
                {"folder": SECANT},
                {"prism_order": "original"},
                {"files_sha256": {}},
                {"original_level": True},
            ):
                with self.assertRaises(ValueError):
                    check_diagnostic_tag(receipt | changes)
            stripped = dict(receipt)
            del stripped["prism_order"]
            stripped["folder"] = SECANT
            with self.assertRaises(ValueError):
                check_diagnostic_tag(stripped)
            shutil.copyfile(
                base / "mesh.json", root / "checked" / DEPTH_X / "mesh.json"
            )
            with self.assertRaisesRegex(ValueError, "mesh.json"):
                select_level(root / "checked", DEPTH_X)

    def test_compensation_and_factor_schedule_bound_to_the_original_r500(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp).resolve()
            prepare(root / "base", 1, REFERENCE)
            base = root / "base" / LEVEL
            raw = (base / "case.json").read_bytes()
            case = json.loads(case_bytes(raw, COMPENSATED_R500))
            opts = case["settings"]["linear_solver"]["options"]
            self.assertEqual(
                opts.pop("ilut"), {"drop_tolerance": 0.0001, "fill_limit": 400}
            )
            self.assertEqual(opts.pop("ilut_after_restarts"), 3)
            self.assertEqual(opts.pop("compensate_after_restarts"), 3)
            self.assertEqual(case, json.loads(case_bytes(raw, RECHECK_R500)))
            job = fixture(root, base, COMPENSATED_R500)
            entry, _ = stage_inputs(job, root / "work")
            check_diagnostic_tag(entry)
            for key in ("ilut_after_restarts", "compensate_after_restarts"):
                for value in (True, 3.0, 4):
                    with self.assertRaises(ValueError):
                        check_diagnostic_tag({**entry, key: value})
            self.assertIs(entry["original_level"], False)

    def test_delayed_ilut_preserves_the_retained_case_and_budget(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp).resolve()
            prepare(root / "base", 1, REFERENCE)
            base = root / "base" / LEVEL
            raw = (base / "case.json").read_bytes()
            case = json.loads(case_bytes(raw, SWITCH_R300))
            options = case["settings"]["linear_solver"]["options"]
            self.assertEqual(options.pop("ilut_after_restarts"), 3)
            factor = options.pop("ilut")
            self.assertEqual(factor, {"drop_tolerance": 0.001, "fill_limit": 200})
            self.assertEqual(case, json.loads(case_bytes(raw, RETAIN_R300)))
            entry, _ = stage_inputs(fixture(root, base, SWITCH_R300), root / "work")
            check_diagnostic_tag(entry)
            self.assertIs(entry["original_level"], False)
            self.assertEqual(entry["gmres_restart"], 300)
            self.assertEqual(entry["ilut_after_restarts"], 3)
            for update in (
                {"folder": RETAIN_R300},
                {"ilut_after_restarts": 3.0},
                {"ilut_after_restarts": 0},
                {"ilut": factor | {"drop_tolerance": 0.01}},
                {"ilut": factor | {"fill_limit": 200.0}},
                {"gmres_restart": 180},
                {"geostatic_recheck_step": True},
            ):
                with self.assertRaises(ValueError):
                    check_diagnostic_tag(entry | update)
            for key in ("ilut", "ilut_after_restarts"):
                with self.assertRaises(ValueError):
                    check_diagnostic_tag({k: v for k, v in entry.items() if k != key})

    def test_first_retention_archive_shares_load_and_fields_with_previous_run(self):
        pair = json.loads((HERE / "retain-r180-pair-25.json").read_bytes())
        self.assertEqual(pair["progress"], 0.25)
        self.assertEqual((pair["nodes"], pair["integration_points"]), (9963, 129600))
        for label, name in (("baseline", "secant"), ("candidate", "retain")):
            record = json.loads((HERE / f"{name}-r180-input.json").read_bytes())
            check_diagnostic_tag(record)
            self.assertIs(record["comparison_measured"], False)
            self.assertEqual(record["five_percent_verdict"], "indeterminate")
            self.assertEqual(pair[label]["job"], record["job_id"])
            self.assertEqual(
                pair[label]["solver_sha256"], record["identity"]["solver_binary_sha256"]
            )
            for key in ("mesh", "ground"):
                self.assertEqual(
                    pair[f"{key}_sha256"], record["files_sha256"][f"{key}.json"]
                )
            self.assertEqual(pair[label]["accepted"], 8)
            self.assertEqual(pair[label]["rejected"], 0)
        settings = pair["candidate"]["settings"].copy()
        self.assertIs(settings.pop("geostatic_retain_iterate"), True)
        self.assertEqual(settings, pair["baseline"]["settings"])
        for k in ("displacement_mm", "effective_stress_kpa", "plastic_microstrain"):
            self.assertEqual(pair[k]["largest_difference"]["norm"], 0)
        self.assertEqual(pair["last_return_differences"]["count"], 0)

    def test_retention_is_a_separate_diagnostic_with_the_same_load_and_tolerances(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp).resolve()
            prepare(root / "base", 1, REFERENCE)
            base = root / "base" / LEVEL
            raw = (base / "case.json").read_bytes()
            case = json.loads(case_bytes(raw, RETAIN_R180))
            self.assertIs(case["settings"].pop("geostatic_retain_iterate"), True)
            self.assertEqual(case, json.loads(case_bytes(raw, SECANT_R180)))
            job = fixture(root, base, RETAIN_R180)
            entry, _ = stage_inputs(job, root / "work")
            check_diagnostic_tag(entry)
            self.assertEqual(entry["folder"], RETAIN_R180)
            self.assertIs(entry["original_level"], False)
            self.assertIs(entry["geostatic_retain_iterate"], True)
            for edit in (
                {"folder": SECANT_R180},
                {"geostatic_retain_iterate": 1},
                {"geostatic_retain_iterate": False},
                {"gmres_restart": 60},
            ):
                with self.assertRaises(ValueError):
                    check_diagnostic_tag(entry | edit)
            tagged = raw.replace(
                b'"settings": {', b'"settings": {"geostatic_retain_iterate": false,'
            )
            self.assertIs(
                json.loads(tagged)["settings"]["geostatic_retain_iterate"], False
            )
            with self.assertRaises(ValueError):
                case_bytes(tagged, RETAIN_R180)

    def test_longer_basis_changes_only_restart(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp).resolve()
            prepare(root / "base", 1, REFERENCE)
            base = root / "base" / LEVEL
            raw = (base / "case.json").read_bytes()
            extended = case_bytes(raw, RETAIN_R300)
            self.assertEqual(extended.count(b'"restart":300'), 1)
            self.assertEqual(
                extended.replace(b'"restart":300', b'"restart":180'),
                case_bytes(raw, RETAIN_R180),
            )
            job = fixture(root, base, RETAIN_R300)
            entry, _ = stage_inputs(job, root / "work")
            check_diagnostic_tag(entry)
            self.assertEqual(entry["folder"], RETAIN_R300)
            self.assertEqual(entry["gmres_restart"], 300)
            self.assertIs(entry["original_level"], False)
            for edit in (
                {"folder": RETAIN_R180},
                {"gmres_restart": 180},
                {"gmres_restart": 300.0},
                {"geostatic_retain_iterate": False},
            ):
                with self.assertRaises(ValueError):
                    check_diagnostic_tag(entry | edit)

    def test_recheck_changes_only_step_setting_and_restart(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp).resolve()
            prepare(root / "base", 1, REFERENCE)
            base = root / "base" / LEVEL
            raw = (base / "case.json").read_bytes()
            case = json.loads(case_bytes(raw, RECHECK_R500))
            self.assertIs(case["settings"].pop("geostatic_recheck_step"), True)
            options = case["settings"]["linear_solver"]["options"]
            self.assertEqual(options["restart"], 500)
            options["restart"] = 300
            self.assertEqual(case, json.loads(case_bytes(raw, RETAIN_R300)))
            entry, _ = stage_inputs(fixture(root, base, RECHECK_R500), root / "work")
            check_diagnostic_tag(entry)
            self.assertIs(entry["geostatic_recheck_step"], True)
            self.assertEqual(entry["gmres_restart"], 500)
            self.assertIs(entry["original_level"], False)
            for update in (
                {"folder": RETAIN_R300},
                {"geostatic_recheck_step": 1},
                {"geostatic_recheck_step": False},
                {"gmres_restart": 180},
                {"geostatic_retain_iterate": False},
            ):
                with self.assertRaises(ValueError):
                    check_diagnostic_tag(entry | update)
            with self.assertRaises(ValueError):
                case_bytes(
                    raw.replace(
                        b'"settings": {',
                        b'"settings": {"geostatic_recheck_step":false,',
                    ),
                    RECHECK_R500,
                )

    def test_restart_and_prediction_preserve_the_mesh_and_tolerances(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp).resolve()
            prepare(root / "base", 1, REFERENCE)
            base = root / "base" / LEVEL
            raw = (base / "case.json").read_bytes()
            case = json.loads(case_bytes(raw, SECANT_R180))
            settings = case["settings"]
            self.assertIs(settings.pop("geostatic_secant"), True)
            options = settings["linear_solver"]["options"]
            self.assertEqual(options["restart"], 180)
            options["restart"] = 60
            self.assertEqual(case, json.loads(case_bytes(raw, H9)))
            job = fixture(root, base, SECANT_R180)
            entry, _ = stage_inputs(job, root / "work")
            self.assertEqual((entry["elements"], entry["nodes"]), (4800, 9963))
            check_diagnostic_tag(entry)
            for edit in (
                {"original_level": True},
                {"folder": H9},
                {"folder": SECANT},
                {"gmres_restart": 120},
                {"geostatic_secant": False},
                {"geostatic_aitken": True},
                {"tangent_perturbation": 1e-7},
            ):
                with self.assertRaises(ValueError):
                    check_diagnostic_tag(entry | edit)
            for other in (H9, SECANT, AITKEN, SECANT_R180):
                with self.assertRaises(ValueError):
                    case_bytes(case_bytes(raw, other), SECANT_R180)
            with self.assertRaises(ValueError):
                case_bytes(raw.replace(b'"restart": 60', b'"restart": 80'), SECANT_R180)

    def test_receipts_exclude_partial_results_and_keep_the_two_variants_separate(self):
        data = json.loads((HERE / "managed-inputs.json").read_bytes())
        left, right = data["aitken"], data["h9"]
        for entry in (left, right):
            check_diagnostic_tag(entry)
            self.assertIs(entry["comparison_measured"], False)
            self.assertEqual(entry["five_percent_verdict"], "indeterminate")
            self.assertEqual((entry["nodes"], entry["elements"]), (9963, 4800))
            self.assertNotIn("displacement_sample_relative_L2_per_depth", entry)
        self.assertNotEqual(left["job_id"], right["job_id"])
        self.assertEqual((left["folder"], right["folder"]), (AITKEN, H9))
        for key in left["files_sha256"]:
            self.assertEqual(
                left["files_sha256"][key] == right["files_sha256"][key],
                key != "case.json",
            )

    def test_pinned_controls_and_labelling(self):
        original = b'{"settings":{"tangent_perturbation": 1e-07}}'
        modified = json.loads(case_bytes(original, AITKEN))
        self.assertTrue(modified["settings"].pop("geostatic_aitken"))
        self.assertEqual(modified, json.loads(original))
        with self.assertRaises(ValueError):
            case_bytes(case_bytes(original, H9), AITKEN)
        with self.assertRaises(ValueError):
            case_bytes(case_bytes(original, AITKEN), AITKEN)
        with self.assertRaises(ValueError):
            case_bytes(original, "unknown")
        expected = dict(folder=AITKEN, **diagnostic_metadata(AITKEN))
        check_diagnostic_tag(expected)
        for changes in (
            {"folder": LEVEL},
            {"original_level": True},
            {"geostatic_aitken": 1},
            {"tangent_perturbation": 1e-9},
            {"folder": H9, "tangent_perturbation": 1e-9},
        ):
            with self.assertRaises(ValueError):
                check_diagnostic_tag(expected | changes)

    def test_private_audit_uses_variant_case_not_series_defaults(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            case = root / "case.json"
            alias = root / "stages.json"
            base = b'{"settings":{"tangent_perturbation": 1e-07}}'
            case.write_bytes(case_bytes(base, SECANT))
            digest = sha(case)
            prepare_verifier_case(root, digest)
            self.assertEqual(case.read_bytes(), alias.read_bytes())
            prepare_verifier_case(root, digest)
            alias.write_bytes(base)
            with self.assertRaisesRegex(ValueError, "stage input differs"):
                prepare_verifier_case(root, digest)
            self.assertEqual(alias.read_bytes(), base)
            case.write_bytes(base)
            with self.assertRaisesRegex(ValueError, "case changed"):
                prepare_verifier_case(root, digest)

    def test_no_partial_or_untrusted_result_can_be_scored(self):
        for state in ("running", "checkpointed", "failed", "prepared"):
            with self.assertRaisesRegex(ValueError, "full gravity"):
                terminal(None, None, {"state": state}, None)
        with self.assertRaisesRegex(ValueError, "trusted producing solver"):
            terminal(
                None,
                {"identity": {"solver_binary_sha256": "0" * 64}},
                {"state": "succeeded", "artifact": "result.json"},
                REFERENCE,
            )
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            with self.assertRaisesRegex(ValueError, "outside the job"):
                audit(root, REFERENCE, root / "inside")
            self.assertFalse((root / "inside").exists())

    def test_secant_stays_separate_from_the_original_and_aitken_cases(self):
        data = {"folder": SECANT, **diagnostic_metadata(SECANT)}
        check_diagnostic_tag(data)
        for change in (
            {"folder": "xy1-ny1"},
            {"source_level": LEVEL},
            {"geostatic_secant": 1},
            {"geostatic_aitken": True},
            {"tangent_perturbation": 1e-9},
        ):
            with self.assertRaises(ValueError):
                check_diagnostic_tag(data | change)
        raw = b'{"settings":{"tangent_perturbation": 1e-07}}'
        for variant in (H9, AITKEN, SECANT):
            with self.assertRaises(ValueError):
                case_bytes(case_bytes(raw, variant), SECANT)
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp).resolve()
            prepare(root / "base", 1, REFERENCE)
            base = root / "base" / "xy1-ny1"
            job = fixture(root, base, SECANT)
            staged, status = stage_inputs(job, root / "work")
            self.assertEqual(status["state"], "running")
            self.assertEqual(staged["folder"], SECANT)
            self.assertEqual((staged["elements"], staged["nodes"]), (1200, 2583))
            self.assertEqual(
                staged["files_sha256"]["reference-map.json"],
                sha(base / "reference-map.json"),
            )
            shutil.copyfile(
                root / "base" / LEVEL / "mesh.json",
                root / "work" / SECANT / "mesh.json",
            )
            with self.assertRaisesRegex(ValueError, "unexpected diagnostic change"):
                select_level(root / "work", SECANT)

    def test_aitken_binding_and_unmodified_661_point_map(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp).resolve()
            prepare(root / "base", 1, REFERENCE)
            job = fixture(root, root / "base" / LEVEL)
            data, status = stage_inputs(job, root / "work")
            self.assertEqual(data["folder"], AITKEN)
            self.assertEqual((data["elements"], data["nodes"]), (4800, 9963))
            self.assertIs(data["original_level"], False)
            self.assertEqual(status["state"], "running")
            self.assertEqual(
                data["files_sha256"]["reference-map.json"],
                sha(root / "base" / LEVEL / "reference-map.json"),
            )
            (job / SOLVER).write_bytes(b"changed")
            with self.assertRaisesRegex(ValueError, "different job file"):
                original(job)
            case = root / "work" / AITKEN / "case.json"
            settings = json.loads(case.read_bytes())
            settings["settings"]["relative_force_tolerance"] = 1e-7
            case.write_text(
                json.dumps(settings, sort_keys=True, separators=(",", ":")) + "\n",
                encoding="utf8",
                newline="\n",
            )
            with self.assertRaisesRegex(ValueError, "diagnostic change"):
                select_level(root / "work", AITKEN)
