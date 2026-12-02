# Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
# SPDX-License-Identifier: Apache-2.0

"""limit/forms.py: the four limit forms, the extrapolation, the stored limits rebuilt."""

import json
import tempfile
import unittest
from pathlib import Path

import numpy as np

from limit import exponents, forms
from limit.profile import PROCESS_OF_RECORD
from limit.stamps import StampRefused

FIXTURES = Path(__file__).resolve().parent / "fixtures"
RATES = exponents.exponents(PROCESS_OF_RECORD)
LANE_BUILDER_RATES = {"SA": 0.449, "MS": 0.743, "MA": 1.0 / 3.0}  # bld-section response.py
FLAT_R4 = ("B1P30-L1-s0101", "B1P30-L2-s0177", "B2-L2-s1542", "B2-L2-s2622")


def ladder(levels, limit=2.0, c=0.3):
    """Q(h) = L - c h^a per type at the sharp limit's rate: a planted known answer."""
    return {
        h: {t: limit - c * (h / levels[0]) ** a for t, a in RATES.items()} for h in levels
    }


class LevelsTest(unittest.TestCase):
    def test_the_level_counts_of_each_form(self):
        h = [0.002, 0.001, 0.0005]
        for form, ok in (
            ("NONE", (1, 2, 3)),
            ("FAMILY-TAIL", (1, 2, 3)),
            ("THEORY", (2,)),
            ("THEORY+CHECK", (3,)),
        ):
            for n in (1, 2, 3):
                with self.subTest(form=form, n=n):
                    if n in ok:
                        self.assertEqual(forms.check_levels(form, h[:n]), h[:n])
                    else:
                        with self.assertRaises(ValueError):
                            forms.check_levels(form, h[:n])

    def test_levels_halve_and_are_positive(self):
        self.assertEqual(
            forms.check_levels("THEORY+CHECK", [0.025, 0.0125, 0.00625]),
            [0.025, 0.0125, 0.00625],
        )
        for bad in ([0.002, 0.0005], [0.001, 0.002], [0.0, 0.0], [-0.002, -0.001]):
            with self.subTest(bad=bad):
                with self.assertRaises(ValueError):
                    forms.check_levels("THEORY", bad)

    def test_an_unknown_form_is_refused(self):
        with self.assertRaises(StampRefused) as ctx:
            forms.check_levels("THEORY2", [0.002, 0.001])
        self.assertEqual(ctx.exception.cause, "STAMP")


class ServeTest(unittest.TestCase):
    def test_the_formula(self):
        self.assertEqual(forms.extrapolate(1.0, 2.0, 1.0), 3.0)
        q = forms.extrapolate(np.array([1.0, 4.0]), np.array([2.0, 5.0]), 1.0)
        self.assertEqual(q.tolist(), [3.0, 6.0])

    def test_theory_and_theory_check_recover_a_planted_limit(self):
        for form, levels in (
            ("THEORY", [0.002, 0.001]),
            ("THEORY+CHECK", [0.002, 0.001, 0.0005]),
        ):
            served = forms.serve(form, levels, ladder(levels), RATES)
            for t in RATES:
                with self.subTest(form=form, t=t):
                    self.assertAlmostEqual(served[t], 2.0, delta=1e-14)

    def test_theory_check_serves_the_finer_pair(self):
        levels = [0.002, 0.001, 0.0005]
        q = ladder(levels)
        q[0.002] = {
            t: v - 0.1 for t, v in q[0.002].items()
        }  # the coarse level plays no part
        served = forms.serve("THEORY+CHECK", levels, q, RATES)
        self.assertEqual(
            served,
            {t: forms.extrapolate(q[0.001][t], q[0.0005][t], RATES[t]) for t in RATES},
        )

    def test_none_serves_the_finest_level(self):
        levels = [0.002, 0.001]
        q = ladder(levels)
        self.assertEqual(forms.serve("NONE", levels, q, RATES), q[0.001])
        self.assertEqual(forms.serve("NONE", [0.002], {0.002: q[0.002]}, RATES), q[0.002])

    def test_family_tail_carries_the_familys_scalar(self):
        q = ladder([0.002, 0.001])
        tail = forms.family_tail(0.002, q[0.002], q[0.001], RATES)
        served = forms.serve("FAMILY-TAIL", [0.002], {0.002: q[0.002]}, RATES, family=tail)
        for t in RATES:
            with self.subTest(t=t):
                self.assertAlmostEqual(served[t], 2.0, delta=1e-14)
        with self.assertRaises(StampRefused):
            forms.serve("FAMILY-TAIL", [0.002, 0.001], q, RATES, family=tail)
        with self.assertRaises(StampRefused):
            forms.serve("FAMILY-TAIL", [0.002], {0.002: q[0.002]}, RATES)

    def test_a_converged_type_is_served_at_the_finest_level_in_every_form(self):
        rates = dict(RATES, MS=None)
        levels = [0.002, 0.001, 0.0005]
        q = ladder(levels)
        tail = forms.family_tail(0.0005, q[0.0005], q[0.0005], rates)
        self.assertEqual(tail.tails["MS"], 0.0)
        for form, lv in (
            ("NONE", levels),
            ("THEORY", levels[1:]),
            ("THEORY+CHECK", levels),
        ):
            with self.subTest(form=form):
                self.assertEqual(forms.serve(form, lv, q, rates)["MS"], q[0.0005]["MS"])
        got = forms.serve("FAMILY-TAIL", levels, q, rates, family=tail)
        self.assertEqual(got["MS"], q[0.0005]["MS"])


class StoredLimitTest(unittest.TestCase):
    """T-D's stored limits: the lane builder's exponents 0.449, 0.743, 1/3 rebuild them."""

    def test_a_stored_response_limit_rebuilds_bit_for_bit(self):
        z = json.loads((FIXTURES / "response-rep000-F-block8.json").read_text())
        for t, a in LANE_BUILDER_RATES.items():
            q2, q1, lim = (np.array(z["%s@%s" % (t, lv)]) for lv in ("2nm", "1nm", "lim"))
            with self.subTest(t=t):
                self.assertTrue(np.array_equal(forms.extrapolate(q2, q1, a), lim))
                full = forms.extrapolate(q2, q1, RATES[t])
                moved = np.max(np.abs(full - lim)) / np.max(np.abs(lim))
                if t == "MA":
                    self.assertLess(moved, 1e-14)
                else:
                    self.assertTrue(0.0 < moved < 1e-4, moved)

    def test_the_device_limits_of_the_flat_r4_records(self):
        for name in FLAT_R4:
            rec = json.loads((FIXTURES / ("flatr4-%s-record.json" % name)).read_text())
            for t, a in LANE_BUILDER_RATES.items():
                for kind in ("direct", "library"):
                    e = rec["device"][t][kind]
                    got = forms.extrapolate(e["2nm"], e["1nm"], a)
                    with self.subTest(name=name, t=t, kind=kind):
                        self.assertLessEqual(abs(got - e["lim"]), 1e-12 * abs(e["lim"]))


class SurfaceCsvTest(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory()
        self.out = Path(self.tmp.name) / "limit.csv"
        config = json.loads((FIXTURES / "dielectric-m2774.json").read_text())
        self.types = forms.interface_types(config)
        self.coarse = FIXTURES / "surface-m2774-r-head60.csv"
        self.fine = FIXTURES / "surface-m2774-r2-head60.csv"

    def tearDown(self):
        self.tmp.cleanup()

    def test_the_interface_types_come_from_the_configuration(self):
        self.assertEqual(self.types, {1: "SA", 2: "SA", 3: "MS", 4: "MS", 5: "MA", 6: "MA"})

    def test_every_q_column_is_extrapolated_in_the_fine_files_layout(self):
        n = forms.extrapolate_surface_csv(
            self.coarse, self.fine, self.out, self.types, RATES
        )
        self.assertEqual(n, 60)
        header, out = forms.read_surface_csv(self.out)
        _, coarse = forms.read_surface_csv(self.coarse)
        fine_header, fine = forms.read_surface_csv(self.fine)
        self.assertEqual(header, fine_header)
        self.assertEqual(list(out), list(fine))
        names = [h.strip() for h in header]
        q_at = [names.index(k) for k in forms.Q_COLUMNS]
        for key, fields in out.items():
            rate = RATES[self.types[int(key[0])]]
            for j, field in enumerate(fields):
                self.assertEqual(len(field), len(fine[key][j]))
                if j in q_at:
                    q = forms.extrapolate(float(coarse[key][j]), float(fine[key][j]), rate)
                    self.assertEqual(field.strip(), "%+.12e" % q)
                else:
                    self.assertEqual(field, fine[key][j])

    def test_a_converged_type_keeps_the_fine_values(self):
        rates = {"SA": None, "MS": None, "MA": None}
        forms.extrapolate_surface_csv(self.coarse, self.fine, self.out, self.types, rates)
        self.assertEqual(self.out.read_text(), self.fine.read_text())

    def test_levels_that_do_not_share_their_rows_are_refused(self):
        short = Path(self.tmp.name) / "short.csv"
        short.write_text("".join(self.coarse.read_text().splitlines(True)[:-1]))
        with self.assertRaises(ValueError):
            forms.extrapolate_surface_csv(short, self.fine, self.out, self.types, RATES)
        twice = Path(self.tmp.name) / "twice.csv"
        lines = self.fine.read_text().splitlines(True)
        twice.write_text("".join(lines + lines[-1:]))
        with self.assertRaises(ValueError):
            forms.read_surface_csv(twice)

    def test_a_missing_or_unknown_q_column_is_refused_by_name(self):
        for new, missing, unknown in (
            ("Q_ij nrm (J)", "['Q_ij normal (J)']", "['Q_ij nrm (J)']"),
            ("normal (J)", "['Q_ij normal (J)']", "[]"),
        ):
            pair = []
            for path in (self.coarse, self.fine):
                renamed = Path(self.tmp.name) / path.name
                renamed.write_text(path.read_text().replace("Q_ij normal (J)", new, 1))
                pair.append(renamed)
            with self.subTest(new=new):
                with self.assertRaises(ValueError) as ctx:
                    forms.extrapolate_surface_csv(*pair, self.out, self.types, RATES)
                said = "Q columns missing %s, unknown %s" % (missing, unknown)
                self.assertIn(said, str(ctx.exception))
                self.assertFalse(self.out.exists())


if __name__ == "__main__":
    unittest.main()
