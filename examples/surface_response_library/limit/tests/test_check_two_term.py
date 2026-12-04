# Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
# SPDX-License-Identifier: Apache-2.0

"""limit/check.py: MA's third-level check by the two-term form (NL-R8 (b)): the two-term limit through three levels, the
stored two-level value's bias REPORTED (never a verdict), SA and MS unchanged; on a synthetic two-term series and on the
nested-levels lane's legs of m978 and m5684 (fixtures/nested-ma-m978-m5684.json)."""

import dataclasses
import json
import unittest
from pathlib import Path

import numpy as np

from limit import check, exponents
from limit.profile import PROCESS_OF_RECORD, Profile

FIXTURES = Path(__file__).resolve().parent / "fixtures"
POINTS = exponents.point_rates(PROCESS_OF_RECORD)
A1, A2 = (
    POINTS["top"],
    POINTS["triple"],
)  # the top corner in air (1/3) and the triple line at the profile of record


def series(L, c1, c2, a1=A1, a2=A2):
    """E(h) = L + c1 h^a1 + c2 h^a2 at h = 1, 1/2, 1/4 (arrays of drives)."""
    return tuple(L + c1 * h**a1 + c2 * h**a2 for h in (1.0, 0.5, 0.25))


class TwoTerm(unittest.TestCase):
    def test_the_rates_are_the_profiles_two_lines(self):
        self.assertEqual(exponents.two_term_rates(PROCESS_OF_RECORD), {"MA": (A1, A2)})
        self.assertEqual((round(A1, 12), round(A2, 6)), (round(1.0 / 3.0, 12), 0.743102))
        rounded = dataclasses.replace(
            PROCESS_OF_RECORD, profile=Profile(0.1, 0.05, 90.0, 0.02, 0.0)
        )
        self.assertEqual(
            exponents.two_term_rates(rounded), {}
        )  # a rounded top: one line left, the one-term check

    def test_a_synthetic_two_term_series_and_its_two_level_bias_are_recovered(self):
        L, c1, c2 = (
            np.array([1.0, 2.0, 3.0]),
            np.array([0.1, -0.3, 0.2]),
            np.array([0.02, 0.05, -0.04]),
        )
        E = series(L, c1, c2)
        np.testing.assert_allclose(check.two_term_limit(*E, A1, A2), L, rtol=1e-12)
        r = check.check_type_two_term(*E, (A1, A2), 1e-2)
        want = (
            c2 * (0.5**A2 + (0.5**A2 - 1.0) / (2.0**A1 - 1.0)) / np.abs(L)
        )  # the c1 term cancels at the rate a1
        np.testing.assert_allclose(r["per_drive"]["bias"], want, rtol=1e-9)
        s = (
            L.sum() + c2.sum() * (0.5**A2 + (0.5**A2 - 1.0) / (2.0**A1 - 1.0)) - L.sum()
        ) / abs(L.sum())
        self.assertAlmostEqual(r["bias"], s, places=12)
        self.assertEqual(
            (r["state"], r["pass"], r["rates"], r["n"]), ("REPORTED", None, [A1, A2], 3)
        )

    def test_no_second_term_no_bias(self):
        r = check.check_type_two_term(
            *series(np.array([1.0]), np.array([0.3]), np.array([0.0])), (A1, A2), 1e-2
        )
        self.assertAlmostEqual(r["bias"], 0.0, places=12)

    def test_ma_is_reported_never_failed_and_sa_ms_are_unchanged(self):
        """a large second term: MA's one-term check fails; under the two-term form it is REPORTED (pass None) with its
        bias; SA and MS bit for bit the records without the two-term argument."""
        e = {
            "SA": series(
                np.array([1.0, 2.0]), np.array([0.1, 0.2]), np.array([0.0, 0.0]), 0.4486, A2
            ),
            "MS": series(
                np.array([1.0, 2.0]), np.array([0.05, 0.1]), np.array([0.0, 0.0]), A2, A2
            ),
            "MA": series(np.array([1.0, 2.0]), np.array([0.1, 0.2]), np.array([0.3, 0.6])),
        }
        rates = {"SA": 0.4486, "MS": A2, "MA": A1}
        plain = check.check_model("3D", e, rates)
        got = check.check_model("3D", e, rates, exponents.two_term_rates(PROCESS_OF_RECORD))
        self.assertFalse(plain["MA"]["pass"])
        self.assertEqual(
            (got["MA"]["state"], got["MA"]["pass"], got["MA"]["error"]),
            ("REPORTED", None, None),
        )
        self.assertGreater(abs(got["MA"]["bias"]), 0.01)  # reported, whatever its size
        self.assertEqual(
            {t: got[t] for t in ("SA", "MS")}, {t: plain[t] for t in ("SA", "MS")}
        )

    def test_the_nested_levels_legs_of_m978_and_m5684(self):
        """the lane's numbers of record (nested-levels-check2.md; NL-R8): the stored L2 at 1/3 is +0.77 | +0.82 % above the
        two-term limit, summed; the lane read the profile's own rates."""
        F = json.loads((FIXTURES / "nested-ma-m978-m5684.json").read_text())
        tt = exponents.two_term_rates(PROCESS_OF_RECORD)
        for m, want in (("m978", 0.77), ("m5684", 0.82)):
            self.assertEqual(F[m]["rates"], exponents.exponents(PROCESS_OF_RECORD))
            lv = F[m]["levels"]
            E = [np.array(lv[n]["MA"]["diag"]) for n in ("N1", "N2", "N4")]
            r = check.check_model("3D", {"MA": E}, {"MA": A1}, tt)["MA"]
            self.assertEqual(round(100.0 * r["bias"], 2), want, m)
            trace = check.check_type_two_term(
                *[np.array([lv[n]["MA"]["trace"]]) for n in ("N1", "N2", "N4")],
                tt["MA"],
                1e-2
            )
            self.assertAlmostEqual(trace["bias"], r["bias"], places=12)


if __name__ == "__main__":
    unittest.main()
