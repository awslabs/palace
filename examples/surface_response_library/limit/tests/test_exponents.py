# Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
# SPDX-License-Identifier: Apache-2.0

"""limit/exponents.py: the wedge exponents from the profile and the per-type rule."""

import dataclasses
import math
import re
import unittest
from pathlib import Path
from unittest import mock

from limit import exponents as X
from limit.profile import PROCESS_OF_RECORD, Profile

FIXTURES = Path(__file__).resolve().parent / "fixtures"


def process(angle=90.0, oe=0.05, top=0.0, bottom=0.0, eps=11.45):
    return dataclasses.replace(
        PROCESS_OF_RECORD,
        profile=Profile(0.1, oe, angle, top, bottom),
        substrate_permittivity=eps,
    )


class AssetRowsTest(unittest.TestCase):
    def test_the_angle_rows_of_the_note_to_1e_4(self):
        """exponents_angle.out (lane idv2-p10ae): 90 / 85 / 80 deg; SA, MS, MA."""
        rows = re.findall(
            r"sidewall (\d+) deg: foot SA a=([\d.]+); triple MS a=([\d.]+); "
            r"top MA a=([\d.]+)",
            (FIXTURES / "exponents_angle.out").read_text(),
        )
        self.assertEqual([r[0] for r in rows], ["90", "85", "80"])
        for angle, sa, ms, ma in rows:
            rates = X.exponents(process(float(angle)))
            with self.subTest(angle=angle):
                self.assertAlmostEqual(rates["SA"], float(sa), delta=0.5e-4)
                self.assertAlmostEqual(rates["MS"], float(ms), delta=0.5e-4)
                self.assertAlmostEqual(rates["MA"], float(ma), delta=0.5e-4)

    def test_the_lambda_rows_of_libcorner_to_1e_4(self):
        """exponents.out: lambda and a of the three points of the process of record."""
        rows = re.findall(
            r"^([\w: ]+?) \(.*?lambda ([\d.]+) .*= ([\d.]+)$",
            (FIXTURES / "exponents.out").read_text(),
            flags=re.M,
        )
        got = dict((name, (float(lam), float(a))) for name, lam, a in rows)
        for name, point in (
            ("pedestal foot", "foot"),
            ("triple line", "triple"),
            ("metal top corner", "top"),
        ):
            with self.subTest(point=point):
                lam = X.point_lambda(PROCESS_OF_RECORD, point)
                self.assertAlmostEqual(lam, got[name][0], delta=0.5e-4)
                self.assertAlmostEqual(2 * lam - 1, got[name][1], delta=0.5e-4)
        lam = X.first_root([(1.5 * math.pi, 11.45)], True, lo=0.05)
        self.assertAlmostEqual(
            lam, got["check: conductor 270 deg in one medium"][0], delta=0.5e-4
        )
        self.assertAlmostEqual(lam, 2.0 / 3.0, delta=1e-13)

    def test_the_rates_are_not_the_lane_builders_rounded_constants(self):
        """The note's tail factors 2.739 / 1.484 came from the constants 0.449 / 0.743; at
        full precision they are 2.7421 / 1.4842 (SA +0.11 %); MA's 1/3 gives 3.8473.
        """
        rates = X.exponents(PROCESS_OF_RECORD)
        self.assertGreater(abs(rates["SA"] - 0.449), 4e-4)
        self.assertGreater(abs(rates["MS"] - 0.743), 1e-4)
        factors = {t: 1.0 / (2.0**a - 1.0) for t, a in rates.items()}
        self.assertAlmostEqual(factors["SA"], 2.7421, delta=1e-4)
        self.assertAlmostEqual(factors["MS"], 1.4842, delta=1e-4)
        self.assertAlmostEqual(factors["MA"], 3.8473, delta=1e-4)
        self.assertAlmostEqual(1.0 / (2.0**0.449 - 1.0), 2.739, delta=5e-4)
        self.assertAlmostEqual(1.0 / (2.0**0.743 - 1.0), 1.484, delta=5e-4)


class AnalyticTest(unittest.TestCase):
    ANGLES = (30.0, 45.0, 60.0, 75.0, 80.0, 85.0, 90.0)

    def test_the_top_corner_is_pi_over_pi_plus_w(self):
        for w in self.ANGLES:
            with self.subTest(w=w):
                lam = X.point_lambda(process(w), "top")
                self.assertAlmostEqual(
                    lam, math.pi / (math.pi + math.radians(w)), delta=1e-13
                )

    def test_the_triple_line_solves_the_fan_equation(self):
        """A conductor fan of two media: eps1 cot(lambda a1) + eps2 cot(lambda a2) = 0."""
        for w in self.ANGLES:
            for eps in (4.0, 11.45):
                for oe in (0.05, 0.0):
                    sectors, pec = X.point_sectors(process(w, oe=oe, eps=eps))["triple"]
                    self.assertTrue(pec)
                    lam = X.point_lambda(process(w, oe=oe, eps=eps), "triple")
                    (a1, e1), (a2, e2) = sectors
                    f = e1 / math.tan(lam * a1) + e2 / math.tan(lam * a2)
                    with self.subTest(w=w, eps=eps, oe=oe):
                        self.assertLess(abs(f), 1e-12 * (e1 + e2))
                        self.assertAlmostEqual(
                            a1 + a2, 2 * math.pi - math.radians(w), delta=1e-14
                        )

    def test_the_foot_solves_the_dielectric_wedge_equation(self):
        """A full turn of two media: |sin(lambda pi)| = k |sin(lambda (pi - a1))|."""
        for w in self.ANGLES:
            for eps in (4.0, 11.45):
                p = process(w, eps=eps)
                (a1, e1), (a2, e2) = X.point_sectors(p)["foot"][0]
                lam = X.point_lambda(p, "foot")
                k = (e1 - e2) / (e1 + e2)
                with self.subTest(w=w, eps=eps):
                    self.assertAlmostEqual(
                        abs(math.sin(lam * math.pi)),
                        k * abs(math.sin(lam * (math.pi - a1))),
                        delta=1e-13,
                    )
                    self.assertAlmostEqual(a1 + a2, 2 * math.pi, delta=1e-14)
                    self.assertTrue(0.5 < lam < 1.0)


class PerTypeRuleTest(unittest.TestCase):
    def test_the_sharp_profile_of_record(self):
        got = X.type_rates(PROCESS_OF_RECORD)
        self.assertEqual(
            {t: x for t, (_, x) in got.items()}, {"SA": "foot", "MS": "triple", "MA": "top"}
        )

    def test_a_rounded_point_leaves_the_list_and_the_triple_line_stays(self):
        cases = (
            (dict(top=0.01), {"SA": "foot", "MS": "triple", "MA": "triple"}),
            (dict(bottom=0.01), {"SA": "triple", "MS": "triple", "MA": "top"}),
            (dict(top=0.01, bottom=0.01), {"SA": "triple", "MS": "triple", "MA": "triple"}),
            (dict(oe=0.0), {"SA": "triple", "MS": "triple", "MA": "triple"}),
        )
        for kw, want in cases:
            for angle in (90.0, 80.0):
                got = X.type_rates(process(angle, **kw))
                with self.subTest(kw=kw, angle=angle):
                    self.assertEqual({t: x for t, (_, x) in got.items()}, want)
                    triple = X.point_rates(process(angle, **kw))["triple"]
                    for t, (rate, point) in got.items():
                        self.assertEqual(rate, X.point_rates(process(angle, **kw))[point])
                        if point == "triple":
                            self.assertEqual(rate, triple)

    def test_each_type_takes_its_slowest_point(self):
        for angle in (30.0, 60.0, 80.0, 90.0):
            rates = X.point_rates(process(angle))
            got = X.exponents(process(angle))
            with self.subTest(angle=angle):
                self.assertEqual(got["SA"], min(rates["foot"], rates["triple"]))
                self.assertEqual(got["MS"], rates["triple"])
                self.assertEqual(got["MA"], min(rates["top"], rates["triple"]))

    def test_a_type_with_no_point_left_is_converged(self):
        with mock.patch.object(X, "singular_points", return_value=["top"]):
            got = X.type_rates(PROCESS_OF_RECORD)
        self.assertEqual(got["MS"], (None, None))
        self.assertEqual(got["SA"], (None, None))
        self.assertEqual(got["MA"][1], "top")

    def test_no_root_is_an_error_never_a_default(self):
        with self.assertRaises(ValueError):
            X.first_root([(1.5 * math.pi, 1.0)], True, lo=0.7, hi=0.9)


if __name__ == "__main__":
    unittest.main()
