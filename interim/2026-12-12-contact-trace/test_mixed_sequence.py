"""End-to-end proposal checks with an exactly soluble one-mode response."""

import unittest
from fractions import Fraction
from types import SimpleNamespace
from unittest.mock import patch

import chain_balance as chain
import numpy as np


def zero(n):
    return np.zeros(n, object)


class MixedSequence(unittest.TestCase):
    def sequence(
        self,
        accelerate,
        *,
        inconsistent=False,
        large=False,
        project=False,
        fine=None,
        center_bound=None,
        mixed=False,
        replay=None,
        automatic=False,
        scale=Fraction(1, 2),
    ):
        # F(t) = 240000000 + t/4 in 10^-18 m. One nonzero free component.
        # Both candidates still go through the same final integration and box.
        self.calls = []
        self.boxes = []

        def integrate(
            exe,
            path,
            base,
            last,
            indices,
            gram=False,
            depth=4,
            compare=False,
            witness=None,
            adaptive=None,
        ):
            self.assertEqual(
                compare, fine is not None and len(self.calls) == (1 if replay else 10)
            )
            self.assertEqual(depth, 5 if compare else 4)
            self.assertEqual(witness is not None, mixed and compare)
            if witness is not None:
                # A single nonzero paired uncertainty on a different node.
                h = zero((15, 25))
                h[0, 1] = 1
                witness.append(([(10**6, h)], Fraction(1, chain.ATTO)))
            self.assertEqual(gram, project)
            self.assertEqual(last, base + 5)
            self.assertEqual(indices, "index")
            self.calls.append((path[0], base, round(path[-1][0] * chain.ATTO)))
            radius = Fraction(2 if large else 0, 10**10)
            if compare and (replay or automatic):
                audit = {}
                choose = adaptive(
                    [(1, 0, None)],
                    ((radius, radius / 2), (radius, radius * fine)),
                    witness.copy(),
                    audit,
                )
                if choose is not False:
                    audit.update(retained=[2])
                    radius *= scale
                    if automatic:
                        witness[0] = ([(10**5, h)], Fraction(1, chain.ATTO))
            if compare:
                return [(1, 0, None)], ((radius, radius / 2), (radius, radius * fine))
            return [(1, 0, None)], (radius, radius / 2) if gram else radius

        def residual(g, v, rows, layout, last):
            y = zero(600)
            t = round(v[0] * chain.ATTO)
            y[0] = 3 * t - 960000000
            if inconsistent and last == 18:
                y[0] += 960000000
            return y, 4 * chain.ATTO, Fraction(4 if large else 0, 10**10), Fraction(1)

        def box(base, response, support, free, layout, *, terms, audit):
            self.boxes.append(terms)
            return zero(600), zero(25), 1, 1

        response = SimpleNamespace(
            step=lambda result: np.asarray(result[0], float) / result[1],
            apply=lambda prior: zero(600),
            defect_parts=lambda r: (zero(600), zero(600)),
            signed_defect=lambda r: (zero(600), zero(600), (r[0], r[1], 0)),
        )
        g = SimpleNamespace(constraint=np.array([np.nan] * 600 + [0.0] * 150))
        data = (
            "path",
            SimpleNamespace(cells=[]),
            zero(25),
            ["raw"],
            ["history"],
            np.zeros(750),
        )
        with (
            patch.object(chain, "controls", lambda v, layout: v),
            patch.object(chain, "sticking", lambda g, k, layout, v: v),
            patch.object(chain, "residual", residual),
        ):
            return chain.solve(
                g,
                None,
                (np.arange(25), np.arange(25, 50), "index"),
                response,
                None,
                SimpleNamespace(exists=lambda: False),
                data,
                (10, 11, 13),
                contact_box=box,
                extra_step=True,
                accelerate=accelerate,
                seed=replay,
                reintegrate=replay is not None,
                refine_unresolved=automatic,
                corrections=0 if replay else 5,
                update_depths=None if replay else (11, 11, 11, 12, 13),
                integrator=integrate,
                patch_loads=True,
                gram_loads=project,
                fine_projection=fine is not None,
                center_bound=center_bound,
                mixed_force=mixed,
                separate_loads=True,
            )

    def test_signed_term_only_changes_the_enclosure_input(self):
        expected = self.sequence(True, large=True, project=True, fine=Fraction(1, 4))
        self.assertNotIn("projected", self.boxes[0])
        seen = []

        def center(support, free, layout, signed):
            self.assertEqual(support.cells, [])
            self.assertEqual(layout[2], "index")
            self.assertEqual(int(free.sum()), 600)
            self.assertEqual(signed[1], 4 * chain.ATTO)
            seen.append(signed)
            return np.arange(25).astype(object)

        actual = self.sequence(
            True, large=True, project=True, fine=Fraction(1, 4), center_bound=center
        )
        self.assertEqual(len(seen), 1)
        self.assertEqual(actual, expected)
        self.assertEqual(self.boxes[0]["projected"].tolist(), list(range(25)))
        with self.assertRaisesRegex(ValueError, "signed center"):
            chain.solve(*([None] * 8), center_bound=center)

    def test_both_final_projections_reach_the_force_check(self):
        old = self.sequence(True, large=True, project=True)
        for fraction in (Fraction(1, 4), Fraction(3, 4)):
            result = self.sequence(True, large=True, project=True, fine=fraction)
            after = result["after"]
            self.assertEqual(old["correction"], result["correction"])
            self.assertEqual(old["refinement"], result["refinement"])
            self.assertEqual(after["gram4_radius_upper"], 100000001)
            self.assertEqual(after["gram5_radius_upper"], 200000000 * fraction + 1)
            self.assertEqual(
                after["radius_upper"],
                min(after["gram4_radius_upper"], after["gram5_radius_upper"]),
            )
            self.assertEqual(
                self.boxes[0]["radius"],
                Fraction(2, 10**10) * min(fraction, Fraction(1, 2)),
            )
            self.assertEqual(
                after["status"], "below" if fraction < Fraction(1, 2) else "unresolved"
            )
        with self.assertRaisesRegex(ValueError, "invalid fine Gram"):
            self.sequence(True, large=True, project=True, fine=2)

    def test_mixed_check_does_not_shrink_the_box_input_or_change_the_solution(self):
        opts = {"large": True, "project": True, "fine": Fraction(1, 4)}
        expected = self.sequence(True, **opts)
        old_radius = self.boxes[0]["radius"]
        actual = self.sequence(True, **opts, mixed=True)
        self.assertEqual(old_radius, self.boxes[0]["radius"])
        pieces, scale = self.boxes[0]["quadrature"]
        self.assertEqual(scale, Fraction(1, chain.ATTO))
        self.assertEqual(pieces[0][0], 10**6)
        a, b = expected.pop("after"), actual.pop("after")
        self.assertEqual(actual, expected)
        self.assertEqual(a["upper"], b["sum_upper"])
        self.assertLessEqual(b["upper"], a["upper"])
        self.assertLessEqual(b["mixed_upper"], b["patch_mixed_upper"])
        self.assertEqual(a["radius_upper"], b["radius_upper"])
        self.assertEqual(b["upper"], min(b["mixed_upper"], b["sum_upper"]))
        with self.assertRaisesRegex(ValueError, "paired residual"):
            self.sequence(True, mixed=True)

    def test_same_candidate_deeper_integration(self):
        opts = {"large": True, "project": True, "mixed": True, "fine": Fraction(3, 4)}
        seed = self.sequence(True, **opts)
        seed["incoming"] = [0] * 25
        self.assertEqual(seed["after"]["status"], "unresolved")
        copy = self.sequence(False, replay=seed, **opts)
        self.assertEqual([c[1] for c in self.calls], [11, 13])
        for key in (
            "record",
            "saved",
            "before",
            "second",
            "coarse",
            "refinement",
            "mix_weights",
            "correction",
            "change_upper",
        ):
            self.assertEqual(copy[key], seed[key])
        self.assertEqual(copy["after"]["status"], "below")
        self.assertEqual(copy["after"]["pilot_last"], 18)
        self.assertEqual(copy["after"]["last"], 19)
        self.assertEqual(self.boxes[0]["radius"], Fraction(1, 2 * 10**10))
        self.assertEqual(copy["selective"]["retained"], [2])
        with self.assertRaisesRegex(ValueError, "fixed mixed candidate"):
            self.sequence(True, replay=seed, **opts)
        for key in ("after", "coarse"):
            bad = {**seed, key: {**seed[key], "visits": -1}}
            with self.assertRaisesRegex(ValueError, "different"):
                self.sequence(False, replay=bad, **opts)
        bad = {**seed, "incoming": [1] * 25}
        with self.assertRaisesRegex(ValueError, "incompatible"):
            self.sequence(False, replay=bad, **opts)

    def test_selective_in_same_integration(self):
        opts = {"large": True, "project": True, "mixed": True}
        below = self.sequence(True, **opts, fine=Fraction(1, 4))
        same = self.sequence(True, **opts, fine=Fraction(1, 4), automatic=True)
        self.assertEqual(same, below)
        self.assertEqual(len(self.calls), 11)
        self.assertEqual(self.boxes[0]["quadrature"][0][0][0], 10**6)
        opts["fine"] = Fraction(3, 4)
        raw = self.sequence(True, **opts)
        raw_calls = self.calls
        self.assertEqual(raw["after"]["status"], "unresolved")
        deeper = self.sequence(True, **opts, automatic=True)
        self.assertEqual(self.calls, raw_calls)
        self.assertEqual(deeper["pilot"], raw["after"])
        self.assertEqual(deeper["after"]["last"], 19)
        self.assertEqual(deeper["after"]["status"], "below")
        self.assertEqual(deeper["selective"]["retained"], [2])
        self.assertEqual(self.boxes[0]["quadrature"][0][0][0], 10**5)
        self.assertEqual(self.boxes[0]["radius"], Fraction(1, 2 * 10**10))
        for k in ("correction", "change_upper", "coarse", "mix_weights", "refinement"):
            self.assertEqual(raw[k], deeper[k])
        worse = self.sequence(True, **opts, automatic=True, scale=Fraction(2))
        self.assertEqual(worse["after"], raw["after"])
        self.assertGreater(
            worse["discarded_refinement"]["upper"], worse["after"]["upper"]
        )
        self.assertEqual(self.boxes[0]["quadrature"][0][0][0], 10**6)
        self.assertEqual(self.boxes[0]["radius"], Fraction(1, 10**10))
        with self.assertRaisesRegex(ValueError, "on-demand"):
            self.sequence(True, automatic=True)
        with self.assertRaisesRegex(ValueError, "on-demand"):
            self.sequence(False, automatic=True, replay=raw, **opts)

    def test_same_checks(self):
        plain = self.sequence(False)
        self.assertNotIn("mix_weights", plain)
        old_calls = [x[:2] for x in self.calls]
        result = self.sequence(True)
        self.assertEqual([x[:2] for x in self.calls], old_calls)
        self.assertEqual(self.calls[0][0], "raw")
        self.assertTrue(all(x[0] == "history" for x in self.calls[1:]))
        self.assertEqual(
            [x[1] for x in self.calls], [10, 10, 10, 11, 11, 11, 11, 12, 13, 11, 13]
        )
        self.assertEqual(result["mix_weights"], [[0, 1], [1, 3]] + [[0, 1]] * 6)
        self.assertEqual(result["correction"], [320000000] + [0] * 599)
        for k in ("saved", "before", "intermediate"):
            self.assertEqual(result[k], plain[k])
        self.assertLess(result["after"]["upper"], plain["after"]["upper"])
        self.assertEqual(result["after"]["status"], "below")
        self.assertEqual(len(self.boxes), 1)

    def test_large_error_excludes_certification(self):
        result = self.sequence(True, large=True)
        self.assertEqual(result["after"]["status"], "unresolved")
        self.assertEqual(self.boxes[0]["radius"], Fraction(2, 10**10))

    def test_disjoint_results(self):
        with self.assertRaisesRegex(ValueError, "disjoint integral"):
            self.sequence(True, inconsistent=True)
        self.assertEqual(self.boxes, [])

    def test_gram_bound_enters_the_enclosure(self):
        result = self.sequence(True, large=True, project=True)
        self.assertEqual(self.boxes[0]["radius"], Fraction(1, 10**10))
        for row in [
            result["saved"],
            result["before"],
            result["intermediate"],
            result["second"],
            *result["refinement"],
            result["coarse"],
            result["after"],
        ]:
            self.assertEqual(row["global_radius_upper"], 400000001)
            self.assertEqual(row["patch_radius_upper"], 200000001)
            self.assertEqual(row["radius_upper"], 100000001)
        self.assertEqual(result["after"]["status"], "unresolved")
