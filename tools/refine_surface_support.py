"""Refine a Tet10 mesh with explicitly selected continuous exterior supports.

Only the requested node sets may acquire a new face trace. Their nodes must
already form an exact union of complete exterior Tet6 faces (by ID). Never
repair partial constraints or match coincident contact faces by position.
"""

import argparse
import copy
import json
from pathlib import Path

import fem_reference as ref
import refine_tet10


def refine_with_supports(mesh, names):
    names = tuple(names)
    if not names or len(set(names)) != len(names) or not all(names):
        raise ValueError("select each continuous support once")
    if mesh.get("schema") != "soil-fem-mesh/3" or not mesh.get("tetrahedra10"):
        raise ValueError("Tet10 mesh required")
    staged = copy.deepcopy(mesh)
    faces = staged.setdefault("face_sets", {})
    topology = ref.topology(mesh)
    exterior = {
        face: set(ref.face_nodes(mesh, owners[0], face).tolist())
        for face, owners in topology.items()
        if len(owners) == 1
    }
    record = {}
    for name in names:
        ids = mesh.get("node_sets", {}).get(name)
        if not ids or len(set(ids)) != len(ids):
            raise ValueError(f"{name}: missing, empty or duplicate node IDs")
        selected = set(ids)
        candidates = [face for face, nodes in exterior.items() if nodes <= selected]
        if name in faces:
            # Preserve existing face inventory/order. An unrelated same-name
            # face set must not be overwritten or extended.
            candidates = [tuple(sorted(f)) for f in faces[name]]
            if len(set(candidates)) != len(candidates) or any(
                f not in exterior for f in candidates
            ):
                raise ValueError(f"{name}: expected distinct exterior faces")
        else:
            faces[name] = [list(face) for face in candidates]
        union = {n for f in candidates for n in exterior[f]}
        if not candidates or union != selected:
            raise ValueError(
                f"{name}: expected a union of complete exterior quadratic faces"
            )
        record[name] = {"faces": len(candidates), "nodes": len(selected)}
    result, audit = refine_tet10.refine(staged)
    for name in names:
        before = set(mesh["node_sets"][name])
        after = set(result["node_sets"][name])
        if (
            not before <= after
            or len(result["face_sets"][name]) != 4 * record[name]["faces"]
        ):
            raise ValueError(f"{name}: inconsistent child trace")
        record[name].update(
            child_faces=len(result["face_sets"][name]),
            child_nodes=len(after),
            added_node_ids=sorted(after - before),
        )
        if name not in mesh.get("face_sets", {}):
            del result["face_sets"][name]
    audit["continuous_supports"] = record
    return result, audit


def run(source, output, names):
    if not __debug__:
        raise RuntimeError("mesh checks require assertions")
    review = output.with_suffix(".refinement.json")
    if output == review or output.exists() or review.exists():
        raise ValueError("use new, distinct mesh and audit paths")
    raw = source.read_bytes()
    result, audit = refine_with_supports(json.loads(raw), names)
    if source.read_bytes() != raw:
        raise ValueError("mesh changed during refinement")
    with output.open("x", encoding="utf-8") as stream:
        json.dump(result, stream, allow_nan=False)
    audit["sha256"] = {
        str(path): refine_tet10.sha(path)
        for path in (
            source,
            output,
            Path(__file__),
            Path(refine_tet10.__file__),
            Path(ref.__file__),
        )
    }
    with review.open("x", encoding="utf-8") as stream:
        json.dump(audit, stream, indent=2, allow_nan=False)
    print(json.dumps(audit["continuous_supports"]))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("source", type=Path)
    parser.add_argument("output", type=Path)
    parser.add_argument("--support", required=True, action="append", metavar="NODE_SET")
    args = parser.parse_args()
    run(args.source.resolve(), args.output.resolve(), args.support)
