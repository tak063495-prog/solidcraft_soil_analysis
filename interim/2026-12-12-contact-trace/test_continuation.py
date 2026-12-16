"""History linkage and force bounds following the six-correction restart."""

import unittest
from fractions import Fraction
from pathlib import Path

import numpy as np
from chain_balance import (
    ATTO,
    LIMIT,
    digest,
    geometry,
    integers,
    load,
    output,
    overlap,
    predecessors,
)
from chain_bounds import history_ratio
from direction_balance import (
    ANGULAR,
    PROJECTED,
    REFINED_841,
    REFINED_846,
    REFINED_846_HASH,
    REFINED_HASH,
    apply_transport,
    attenuate,
    certificate,
    prior_files,
)


class Continuation(unittest.TestCase):
    def check_interval(self, record):
        center = record["center_floor"]
        radius = record["radius_upper"]
        prior = record["history_upper"]
        self.assertGreaterEqual(center, 0)
        self.assertGreaterEqual(radius, 1)
        self.assertGreaterEqual(prior, 0)
        lo = max(0, center - radius - prior)
        hi = center + 1 + radius + prior
        if "mixed_upper" in record:
            self.assertEqual(record["sum_upper"], hi)
            self.assertLessEqual(record["mixed_upper"], record["patch_mixed_upper"])
            self.assertGreaterEqual(record["mixed_upper"], lo)
            hi = min(hi, record["mixed_upper"])
        self.assertEqual((record["lower"], record["upper"]), (lo, hi))
        status = (
            "below"
            if hi < ATTO * LIMIT
            else "exceeds"
            if lo > ATTO * LIMIT
            else "unresolved"
        )
        self.assertEqual(record["status"], status)
        self.assertEqual(record["last"], record["depth"] + 5)
        self.assertGreater(record["visits"], 0)
        if "global_radius_upper" in record:
            self.assertLessEqual(radius, record["global_radius_upper"])
        if "patch_radius_upper" in record:
            self.assertLessEqual(radius, record["patch_radius_upper"])
            self.assertLessEqual(
                record["patch_radius_upper"], record["global_radius_upper"]
            )
        if "gram4_radius_upper" in record:
            four, five = record["gram4_radius_upper"], record["gram5_radius_upper"]
            self.assertLessEqual(four, record["patch_radius_upper"])
            self.assertEqual(min(four, five), radius)

    def check_summary(self, step, rows):
        lower = [min(r[key]["lower"] for r in rows) for key in ("saved", "before")]
        upper = [
            max(r["after"][key] for r in rows) for key in ("history_upper", "upper")
        ]
        factor = max(r["factor_ppb"] for r in rows)
        error = max(r["corrected_error_upper"] for r in rows)

        def decimal(v, d):
            a, b = divmod(v, 10**d)
            return f"{a}.{b:0{d}d}"

        cells = [decimal(x, 8) for x in lower + upper] + [
            decimal(factor, 9),
            decimal(error, 6),
        ]
        text = Path(__file__).with_name("CONTINUATION.ja.md").read_text(encoding="utf8")
        (line,) = [s for s in text.splitlines() if s.startswith(f"| [{step}](")]
        self.assertEqual(line.split(" | ")[1:5], cells[:4])
        self.assertTrue(line.endswith(" | " + " | ".join(cells) + " |"))

    def test_restart_selection(self):
        refined = load(REFINED_841)
        self.assertEqual(prior_files(841), {})
        self.assertEqual(prior_files(842), {841: REFINED_841})
        chain, end = predecessors(
            842,
            load(output(836))["source"],
            angular=refined["source"],
            replacements=prior_files(842),
        )
        self.assertEqual(chain[841], refined)
        self.assertEqual(end, REFINED_HASH)
        self.assertNotEqual(end, digest(output(841)))
        with self.assertRaisesRegex(ValueError, "sequence"):
            predecessors(843, load(output(836))["source"], angular=refined["source"])

    def test_next_restart(self):
        refined = load(REFINED_846)
        self.assertEqual(prior_files(846), {841: REFINED_841})
        self.assertEqual(prior_files(847), {841: REFINED_841, 846: REFINED_846})
        chain, end = predecessors(
            847,
            load(output(836))["source"],
            angular=refined["source"],
            replacements=prior_files(847),
        )
        self.assertEqual(chain[846], refined)
        self.assertEqual(end, REFINED_846_HASH)
        self.assertNotEqual(end, digest(output(846)))

    def test_857_refinement(self):
        import direction_balance as db
        import fast_chain
        import feedback_857 as fb

        self.assertEqual(db.prior_files(858)[857], db.REFINED_857)
        seed = db.refinement(857)
        current = load(db.REFINED_857)
        self.assertEqual(current["reference"], db.RAW_857)
        self.assertEqual(current["prior"], db.REFINED_856_HASH)
        self.assertEqual(current["executor"], fast_chain.EXECUTOR)
        self.assertEqual(current["step"], 857)
        self.assertEqual(current["units"], ATTO)
        self.assertEqual(current["history_check"], "projected_feedback")
        incoming = fb.verified(load(fb.PRE))
        self.assertEqual(set(current["sides"]), {"plus", "minus"})
        prior = load(db.REFINED_856)
        g = geometry()
        f, q = integers(g.load)
        scale = Fraction(f @ f, q * q)
        for side, row in current["sides"].items():
            base = seed["sides"][side]
            for key in (
                "record",
                "incoming",
                "saved",
                "before",
                "second",
                "intermediate",
                "mix_weights",
                "refinement",
                "correction",
                "possible_cells",
                "change_upper",
                "coarse",
                "transport",
            ):
                self.assertEqual(row[key], base[key])
            self.assertEqual(row["transport"], incoming[side])
            self.assertEqual(row["incoming"], incoming[side]["incoming"])
            self.assertEqual(len(row["correction"]), 600)
            self.assertEqual(base["after"]["status"], "unresolved")
            self.assertLess(row["after"]["upper"], base["after"]["upper"])
            self.assertLess(row["after"]["upper"], ATTO * LIMIT)
            self.assertEqual(row["after"]["status"], "below")
            self.assertEqual(row["saved"]["status"], "exceeds")
            self.assertEqual(row["before"]["status"], "exceeds")
            self.assertLess(row["change_upper"] + row["corrected_error_upper"], 10**9)
            self.assertTrue(0 < row["factor_ppb"] < 10**9)
            self.assertTrue(
                np.all(np.array(row["outgoing"]) >= prior["sides"][side]["outgoing"])
            )
            for item in (
                base["pilot"],
                base["after"],
                row["after"],
                row["coarse"],
                row["before"],
                *row["refinement"],
            ):
                self.check_interval(item)
                self.assertEqual(
                    item["history_upper"],
                    history_ratio(np.array(row["incoming"], object), scale),
                )
            self.assertIn(row["after"]["depth"], [14, 15])
            if row["after"]["depth"] == 15:
                self.check_interval(row["pilot"])
                self.assertEqual(row["pilot"]["depth"], 14)
                self.assertTrue(row["selective"]["retained"])
                overlap(row["after"], row["pilot"])
            overlap(row["after"], base["after"])
            overlap(row["after"], row["coarse"])
        self.check_summary(857, list(current["sides"].values()))

    def test_following_steps(self):
        f, q = integers(geometry().load)
        scale = Fraction(f @ f, q * q)
        head = REFINED_841
        for j in range(842, 857):
            path = prior_files(j + 1).get(j, output(j))
            report = load(path)
            prior = load(head)
            self.assertEqual(report["prior"], digest(head))
            self.assertEqual(report["step"], j)
            self.assertEqual(report["direction"], PROJECTED)
            self.assertEqual(report["units"], ATTO)
            self.assertEqual(report["source"], prior["source"])
            self.assertEqual(report["angular"], ANGULAR)
            self.assertEqual(report["contraction_space"], "signed_patches")
            self.assertEqual(report["patch_depth"], 5)
            if j >= 843:
                self.assertEqual(report["patch_area"], "occupied_products")
                self.check_summary(j, list(report["sides"].values()))
            if j >= 847:
                self.assertEqual(report["quadrature_bound"], "paired_patches")
            if j >= 848:
                self.assertEqual(report["correction_method"], "anderson_1_same_depth")
            if j >= 849:
                self.assertEqual(report["patch_projection"], "gram_product")
            if j >= 850:
                self.assertEqual(report["final_projection_depths"], [4, 5])
            if j >= 851:
                self.assertEqual(report["jump_gain"], "common_incident_direction")
                self.assertEqual(report["center_jump"], "signed_control")
            if j == 852:
                import direction_balance as db
                import fast_chain

                self.assertEqual(path, db.REFINED_852)
                self.assertEqual(digest(path), db.REFINED_852_HASH)
                self.assertEqual(report["reference"], db.RAW_852)
                self.assertEqual(report["executor"], fast_chain.EXECUTOR)
                self.assertEqual(
                    report["additional_integration"], "two_thirds_per_visit"
                )
            if j == 854:
                from direction_balance import REFINED_854, REFINED_854_HASH

                self.assertEqual(path, REFINED_854)
                self.assertEqual(digest(path), REFINED_854_HASH)
                self.assertEqual(report["reference"], digest(output(854)))
                self.assertEqual(report["history_check"], "stepwise_sector_product")
            if j == 853:
                import fast_chain

                self.assertEqual(
                    digest(path),
                    "c6015d319fb4328cac4856077c198cc372c018ce3f0b9079ce3758c7a539dc7d",
                )
                self.assertEqual(report["executor"], fast_chain.EXECUTOR)
                self.assertEqual(
                    report["additional_integration"],
                    "if_unresolved_two_thirds_per_visit",
                )
            if j >= 852:
                self.assertEqual(report["residual_bound"], "paired_cross_terms")
                self.assertEqual(report["quadrature_response"], "split_paired_loads")
            if j == 855:
                self.assertEqual(
                    digest(path),
                    "724fd43267cde2a77803f587425365222069bba66f5e87336dc810beb172bcd4",
                )
            if j >= 855:
                preflight = load(path.with_name(f"transport-{j}.json"))
                self.assertEqual(preflight["prior"], report["prior"])
                self.assertEqual(
                    report["history_check"],
                    "projected_feedback" if j == 856 else "stepwise_sector_product",
                )
            for side, proof in certificate(j).items():
                with self.subTest(step=j, side=side):
                    old = prior["sides"][side]
                    row = report["sides"][side]
                    self.assertEqual(row["record"], old["record"])
                    self.assertEqual(row["record"], proof["record"])
                    out = np.array(old["outgoing"], object)
                    carry = attenuate(out, proof["rate_ppb"])
                    if j >= 855:
                        self.assertEqual(row["transport"], preflight["sides"][side])
                        carry = apply_transport(preflight["sides"], side, carry)
                    self.assertEqual(row["incoming"], carry.tolist())
                    self.assertTrue(np.all(row["outgoing"] >= out))
                    self.assertEqual(row["saved"]["history_upper"], 0)
                    for k in ("saved", "before"):
                        self.assertEqual(row[k]["status"], "exceeds")
                        self.assertGreater(row[k]["lower"], ATTO * LIMIT)
                    self.assertEqual(
                        [r["depth"] for r in row["refinement"]],
                        [11, 11, 11, 12, 13]
                        if j >= 847
                        else [11, 11, 12, 13]
                        if j == 846
                        else [11, 11, 12 if j >= 844 else 11],
                    )
                    self.assertEqual(row["coarse"]["depth"], 11)
                    self.assertEqual(row["after"]["depth"], 14 if j >= 852 else 13)
                    self.check_interval(row["saved"])
                    if j >= 851:
                        terms = row["load_bounds"]
                        self.assertEqual(len(terms["center"]), 25)
                        self.assertEqual(
                            terms["center"],
                            [
                                min(a, b)
                                for a, b in zip(
                                    terms["projected_center"],
                                    terms["unsigned_center"],
                                    strict=True,
                                )
                            ],
                        )
                    if j == 852:
                        original = load(output(852))["sides"][side]
                        for key in (
                            "saved",
                            "before",
                            "intermediate",
                            "second",
                            "refinement",
                            "coarse",
                            "mix_weights",
                            "correction",
                            "change_upper",
                            "incoming",
                            "possible_cells",
                            "record",
                        ):
                            self.assertEqual(row[key], original[key])
                    if j >= 852:
                        first = original["after"] if j == 852 else row["pilot"]
                        self.check_interval(first)
                        self.assertEqual(first["depth"], 13)
                        a = row["after"]
                        self.assertEqual(first["status"], "unresolved")
                        self.assertEqual(
                            (a["pilot_depth"], a["pilot_last"]),
                            (first["depth"], first["last"]),
                        )
                        overlap(first, a)
                        self.assertLess(a["radius_upper"], first["radius_upper"])
                        if j == 854:
                            self.assertEqual(
                                row["transport"]["old_history_upper"],
                                first["history_upper"],
                            )
                            self.assertLess(a["history_upper"], first["history_upper"])
                        elif j == 856:
                            self.assertEqual(
                                row["feedback"]["original"], first["history_upper"]
                            )
                            self.assertLess(a["history_upper"], first["history_upper"])
                        else:
                            self.assertEqual(a["history_upper"], first["history_upper"])
                        part = row["selective"]
                        self.assertTrue(
                            0
                            < len(part["retained"])
                            <= len(part["selected"])
                            <= part["patches"]
                        )
                        self.assertEqual(
                            len(part["selected"]), len(set(part["selected"]))
                        )
                        self.assertEqual(
                            len(part["retained"]), len(set(part["retained"]))
                        )
                        self.assertTrue(
                            set(part["retained"])
                            <= set(part["selected"])
                            <= set(range(part["patches"]))
                        )
                        self.assertLess(part["refined_error"], part["patch_error"])
                        self.assertGreaterEqual(
                            3 * part["selected_error"], 2 * part["patch_error"]
                        )
                        self.assertTrue(
                            0
                            < part["selected_visits"]
                            <= part["pilot_visits"]
                            <= first["visits"]
                        )
                    if j >= 852:
                        bounds = row["load_bounds"]
                        self.assertEqual(len(bounds["paired"]), 25)
                        self.assertEqual(
                            bounds["paired"],
                            [
                                min(triple)
                                for triple in zip(
                                    bounds["paired_ball"],
                                    bounds["paired_projected"],
                                    bounds["paired_split"],
                                    strict=True,
                                )
                            ],
                        )
                    self.assertEqual("gram4_radius_upper" in row["after"], j >= 850)
                    self.assertEqual("gram5_radius_upper" in row["after"], j >= 850)
                    self.assertEqual("patch_radius_upper" in row["saved"], j >= 849)
                    self.assertEqual("global_radius_upper" in row["saved"], j >= 847)
                    if j >= 848:
                        self.assertEqual(len(row["mix_weights"]), 8)
                        for k, (num, den) in enumerate(row["mix_weights"]):
                            self.assertTrue(den > 0 and 0 <= num <= den)
                            if k in (0, 2, 6, 7):
                                self.assertEqual([num, den], [0, 1])
                    for record in (
                        row["before"],
                        row["intermediate"],
                        row["second"],
                        *row["refinement"],
                        row["coarse"],
                        row["after"],
                    ):
                        self.check_interval(record)
                        self.assertEqual("patch_radius_upper" in record, j >= 849)
                        self.assertEqual("global_radius_upper" in record, j >= 847)
                        bounds = carry
                        if j in (854, 856) and record is row["after"]:
                            key = "feedback" if j == 856 else "transport"
                            bounds = np.array(row[key]["incoming"], object)
                            self.assertTrue(np.all(bounds <= carry))
                        self.assertEqual(
                            record["history_upper"], history_ratio(bounds, scale)
                        )
                    overlap(row["coarse"], row["after"])
                    self.assertEqual("mixed_upper" in row["after"], j >= 852)
                    self.assertEqual(row["after"]["status"], "below")
                    self.assertLess(row["after"]["upper"], ATTO * LIMIT)
                    self.assertTrue(0 < row["factor_ppb"] < 10**9)
                    self.assertEqual(len(row["correction"]), 600)
                    self.assertLess(
                        row["change_upper"] + row["corrected_error_upper"], 10**9
                    )
            head = path
