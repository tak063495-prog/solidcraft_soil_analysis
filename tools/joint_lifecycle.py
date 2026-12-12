"""Map complete schema-15 histories to quadrature rows, preserving regional archives."""

import math

POLICIES = {
    None: -1,
    "transfer_force": 0,
    "stress_free": 1,
    "transfer_force_face_mean": 2,
}


def check(ok, message):
    if not ok:
        raise ValueError("JOINT lifecycle: " + message)


def finite(x):
    check(type(x) in (int, float) and math.isfinite(x), "non-finite quantity")
    return x


def point_ledger(result, frame):
    """Return one lifecycle entry per point in the solver's integration order.

    Mesh-level face indices are local to a joint. Material ledgers may be
    replaced by face ledgers at a domain change, including after a death.
    """
    layout = result["joint_integration_points"]
    definitions = result["case"]["joint_system"]["joints"]
    policies = {d["id"]: d.get("birth_policy") for d in definitions}
    check(
        len(policies) == len(definitions) and any(policies.values()),
        "missing or duplicate policy definition",
    )
    state = frame["state"]
    points = state["joints"]["points"]
    reported = frame["joint_results"]["points"]
    owners = state["active_elements"]
    entries = state["joints"]["lifecycle"]
    check(
        entries and len(layout) == len(points) == len(reported) and len(layout) > 0,
        "incomplete ledger",
    )
    split = entries[0].get("region") is not None
    groups = {}
    for i, p in enumerate(layout):
        check(
            p["joint_id"] in policies
            and type(p["face_index"]) is int
            and p["face_index"] >= 0,
            "unknown joint or face",
        )
        key = (p["joint_id"], p["face_index"] if split else None)
        groups.setdefault(key, []).append(i)
    expected = list(groups) if split else [(k, None) for k in policies]
    check(
        len(entries) == len(expected) == len(groups),
        "missing or duplicate ledger entry",
    )
    ledger = [None] * len(layout)
    for entry, (joint, face) in zip(entries, expected, strict=True):
        indices = groups[(joint, face)]
        policy = policies[joint]
        region = entry.get("region")
        check(
            entry["joint_id"] == joint
            and entry["policy"] == policy
            and policy in POLICIES,
            "joint or policy mismatch",
        )
        check((region is not None) == split, "mixed region and material entries")
        if split:
            check(
                type(region["face_index"]) is int and region["face_index"] == face,
                "wrong face order",
            )
            area = math.fsum(finite(layout[i]["weight_m2"]) for i in indices)
            check(
                area > 0
                and math.isclose(area, finite(region["area_m2"]), rel_tol=1e-12),
                "face area mismatch",
            )
        active, tied, gen = entry["active"], entry["tied"], entry["generation"]
        archives = entry["archived"]
        check(
            type(active) is bool and type(tied) is bool and not (active and tied),
            "invalid activity",
        )
        check(
            policy is not None or (active and gen == 0),
            "legacy contact has generations",
        )
        check(
            type(gen) is int
            and gen == len(archives) + int(active and policy is not None),
            "wrong generation",
        )
        for i in indices:
            p = layout[i]
            ledger[i] = entry
            both = True
            for side in ("owner_a", "owner_b"):
                idx = p[side]
                check(
                    type(idx) is int
                    and 0 <= idx < len(owners)
                    and type(owners[idx]) is bool,
                    "bad owner index",
                )
                if split:
                    check(
                        type(region[side]) is int and idx == region[side],
                        "face owner mismatch",
                    )
                both = both and owners[idx]
            row = reported[i]
            check(
                type(row["index"]) is int
                and row["index"] == i
                and row["active"] is (active and both),
                "active point mismatch",
            )
            birth = points[i].get("birth")
            check(
                (gen > 0) == (birth is not None),
                "missing or unexpected birth reference",
            )
            if birth is not None and policy == "stress_free":
                check(
                    birth["initial_traction_kpa"] == [0, 0, 0],
                    "nonzero stress-free birth force",
                )
        for generation, archive in enumerate(archives, 1):
            check(
                type(archive["generation"]) is int
                and archive["generation"] == generation
                and len(archive["points"]) == len(indices),
                "archive generation or size mismatch",
            )
            work = []
            for i, (idx, s) in zip(indices, archive["points"], strict=True):
                check(
                    type(idx) is int
                    and i == idx
                    and s["normal"] == layout[i]["normal"]
                    and s.get("birth") is not None,
                    "archive point mismatch",
                )
                if not active and generation == gen:
                    check(points[i] == s, "frozen point changed")
                work.append(
                    finite(layout[i]["weight_m2"]) * finite(s["endpoint_work_kpa_m"])
                )
            if split:
                check(
                    math.isclose(
                        math.fsum(work),
                        finite(archive["endpoint_work_kn_m"]),
                        rel_tol=1e-12,
                        abs_tol=1e-14 * math.fsum(map(abs, work)),
                    ),
                    "frozen face work mismatch",
                )
            else:
                check(
                    archive.get("endpoint_work_kn_m") is None,
                    "unexpected regional work",
                )
    return ledger


def history_ledgers(result):
    """Check continuity by point, even when a material ledger splits into faces."""
    ledgers = []
    previous = None
    for frame in result["frames"]:
        ledger = point_ledger(result, frame)
        points = frame["state"]["joints"]["points"]
        # The complete archive of a former generation must remain unchanged
        # when it is redistributed among face entries.
        frozen = {}
        for entry in frame["state"]["joints"]["lifecycle"]:
            for archive in entry["archived"]:
                for i, point in archive["points"]:
                    frozen[(i, archive["generation"])] = point
        if previous is not None:
            old_points, old_frozen = previous
            check(
                all(frozen.get(k) == v for k, v in old_frozen.items()),
                "archive changed across frames",
            )
            for i, entry in enumerate(ledger):
                old = ledgers[-1][i]
                delta = entry["generation"] - old["generation"]
                check(delta in (0, 1), "inconsistent generation order")
                if delta == 0:
                    check(
                        points[i].get("birth") == old_points[i].get("birth"),
                        "changed birth reference",
                    )
                    check(
                        finite(points[i]["accumulated_plastic_slip_m"])
                        >= finite(old_points[i]["accumulated_plastic_slip_m"]),
                        "decreasing slip within a generation",
                    )
        previous = (points, frozen)
        ledgers.append(ledger)
    return ledgers
