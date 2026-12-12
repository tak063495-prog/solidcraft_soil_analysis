"""Alternate active contact rules for the seven-stage P4 wet-column study."""

from copy import deepcopy
from types import SimpleNamespace

import numpy as np

RULES = ("duffy", "rotate-1", "rotate-2", "symmetric")


def points(order, rule):
    if type(order) is not int or order < 1 or rule not in RULES:
        raise ValueError("invalid contact rule or order")
    return (6 if rule == "symmetric" else 2) * order**2


def rotated(inputs, rotation, canonical):
    # Reorient only the active trace in a private copy. The Q10 load and
    # Q6 observation operators are always built separately on the input mesh.
    mesh, ground, case = inputs
    mesh = deepcopy(mesh)
    (joint,) = case["joint_system"]["joints"]
    faces = mesh["face_sets"][joint["side_a"]]
    for i, vertices in enumerate(faces):
        if len(vertices) != 3 or len(set(vertices)) != 3:
            raise ValueError("expected three different trace vertices")
        if canonical:
            vertices = sorted(vertices, key=mesh["nodes"].__getitem__)
        faces[i] = vertices[rotation:] + vertices[:rotation]
    return [mesh, ground, case]


def build(inputs, degree, order, rule, geometry):
    expected = points(order, rule)
    if rule == "duffy":
        return geometry(inputs, degree, order)
    if rule != "symmetric":
        return geometry(rotated(inputs, int(rule[-1]), False), degree, order)

    # Each Duffy product rule singles out one vertex. Its two remaining
    # coordinates are already exchanged by the second 1D Gauss rule.
    # Build a single set of histories from all three choices, not an average
    # of solutions from three different equilibrium paths.
    parts = [geometry(rotated(inputs, r, True), degree, order) for r in range(3)]
    for part in parts[1:]:
        for key in ("k", "initial", "constraint", "nodes"):
            np.testing.assert_array_equal(getattr(part, key), getattr(parts[0], key))
        np.testing.assert_allclose(part.load, parts[0].load, rtol=0, atol=1e-11)
    result = SimpleNamespace(**vars(parts[0]))
    for key in ("scalar_c", "area", "parents", "positions"):
        setattr(result, key, np.concatenate([getattr(part, key) for part in parts]))
    result.area /= 3
    result.system = SimpleNamespace(
        **{
            key: np.concatenate([getattr(part.system, key) for part in parts])
            for key in ("normal", "kn", "kt", "mu")
        }
    )
    if result.area.shape != (expected,) or np.any(result.area <= 0):
        raise ValueError("invalid combined rule")
    return result
