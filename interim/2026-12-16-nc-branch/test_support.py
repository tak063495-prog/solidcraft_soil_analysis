import copy
import sys
import unittest
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "tools"))
from nc_excavation_cases import inputs
from refine_surface_support import refine_with_supports


class SurfaceSupport(unittest.TestCase):
    def setUp(self):
        self.mesh = inputs("coarse")[0]

    def test_only_requested_support_is_promoted(self):
        before = copy.deepcopy(self.mesh)
        control = inputs("original")[0]
        actual, audit = refine_with_supports(self.mesh, ["bottom"])
        self.assertEqual(self.mesh, before)
        row = audit["continuous_supports"]["bottom"]
        self.assertEqual(
            (row["faces"], row["nodes"], row["child_faces"], row["child_nodes"]),
            (2, 9, 8, 25),
        )
        self.assertEqual(len(row["added_node_ids"]), 16)
        self.assertEqual(
            actual["node_sets"]["bottom"],
            [i for i, x in enumerate(actual["nodes"]) if x[2] == 0],
        )
        actual["node_sets"]["bottom"] = before["node_sets"]["bottom"]
        self.assertEqual(actual, control)

    def test_split_face_does_not_include_its_neighbour(self):
        ids = self.mesh["node_sets"]["Seam:a"]
        self.mesh["node_sets"]["contact_support"] = ids
        actual, _ = refine_with_supports(self.mesh, ["contact_support", "bottom"])
        sets = actual["node_sets"]
        self.assertEqual(sets["contact_support"], sets["Seam:a"])
        self.assertFalse(set(sets["contact_support"]) & set(sets["Seam:b"]))

    def test_reject_partial_face_or_conflicting_trace(self):
        for name in [[], [""], ["bottom", "bottom"], ["absent"]]:
            with self.assertRaises(ValueError):
                refine_with_supports(self.mesh, name)
        self.mesh["face_sets"]["bottom"] = self.mesh["face_sets"]["top"]
        with self.assertRaises(ValueError):
            refine_with_supports(self.mesh, ["bottom"])
        del self.mesh["face_sets"]["bottom"]
        self.mesh["node_sets"]["bottom"].pop()
        with self.assertRaises(ValueError):
            refine_with_supports(self.mesh, ["bottom"])

    def test_orders_only_change_volume_quadrature(self):
        for label in ["original", "supported", "supported-coarse"]:
            mesh, ground, case = inputs(label)
            for n in [4, 5]:
                self.assertEqual(
                    inputs(label, order=n),
                    (dict(mesh, quadrature_order=n), ground, case),
                )
        with self.assertRaises(ValueError):
            inputs("original", order=2)
