# Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
# SPDX-License-Identifier: Apache-2.0

"""limit/convergence.py: S2.12's record, its refusal on the graded types, the one retry."""

import json
import math
import unittest
from pathlib import Path
from unittest import mock

import numpy as np

from limit import convergence as C
from limit import stamps

FIXTURES = Path(__file__).resolve().parent / "fixtures"
STORED = ("rep000-F", "rep002-F", "rep009-F", "rep032-F", "B1P30-L1-s0005-N")


def geometric(r, delta, n=1):
    """Orders p - 1, p, p + 1 and the coarser level with the last move ratio r and the last
    relative move delta (E_(p+1) = 1)."""
    d_hi = delta
    d_lo = d_hi / r if r > 0 else 1.0
    e_hi = np.ones(n)
    return [e_hi - d_hi - d_lo, e_hi - d_hi, e_hi, e_hi - d_hi - 0.002]


def record(failing=(), n=3):
    """A model whose types in failing carry b_conv 1.1 % at r 0.5 (refused at eps 1 %)."""
    e = {t: geometric(0.5, 0.011 if t in failing else 0.004, n) for t in ("SA", "MS", "MA")}
    return C.model_record(e, 4, 0.001, 0.002)


class ProbeTest(unittest.TestCase):
    def one(self, r, delta):
        return C.probe_record(*geometric(r, delta), 0.01)

    def test_a_geometric_ratio_of_one_half_passes(self):
        p = self.one(0.5, 0.004)
        self.assertAlmostEqual(p["r"][0], 0.5, delta=1e-12)
        self.assertAlmostEqual(p["b_conv"][0], 0.004, delta=1e-12)
        self.assertEqual((p["refused"], p["n_refused"], p["n"]), ([False], 0, 1))
        self.assertAlmostEqual(p["h_move"][0], 0.002, delta=1e-12)

    def test_a_ratio_above_the_cap_is_refused(self):
        self.assertEqual(self.one(0.9, 1e-4)["refused"], [True])
        self.assertEqual(self.one(0.8, 1e-4)["refused"], [False])

    def test_a_bound_above_the_bar_is_refused(self):
        p = self.one(0.5, 0.011)
        self.assertAlmostEqual(p["b_conv"][0], 0.011, delta=1e-12)
        self.assertEqual(p["refused"], [True])
        self.assertEqual(C.probe_record(*geometric(0.5, 0.011), 0.02)["refused"], [False])

    def test_moves_that_do_not_shrink_or_do_not_move(self):
        p = self.one(1.5, 1e-4)
        self.assertTrue(math.isinf(p["b_conv"][0]))
        self.assertEqual(p["refused"], [True])
        e = [np.ones(1)] * 4
        p = C.probe_record(*e, 0.01)
        self.assertEqual((p["r"][0], p["b_conv"][0], p["refused"]), (0.0, 0.0, [False]))
        p = C.probe_record(np.ones(1), np.ones(1), np.array([1.001]), np.ones(1), 0.01)
        self.assertTrue(math.isinf(p["r"][0]))
        self.assertEqual(p["refused"], [True])

    def test_the_verdict_of_a_type_is_the_summed_forms(self):
        e = geometric(0.5, 0.004, n=2)
        e[0] = e[0] + np.array(
            [+0.006, -0.006]
        )  # each drive off the ladder, their sum on it
        e[2] = e[2] + np.array([-0.01, +0.01])
        rec = C.type_record(*e, 0.01)
        self.assertEqual(rec["per_drive"]["n_refused"], 2)
        self.assertTrue(rec["converged"])


class GradedTypesTest(unittest.TestCase):
    """P10AE-R15: the refusal and the one retry are taken on SA and MS only."""

    def test_the_graded_types_are_named_in_one_place(self):
        self.assertEqual(C.GRADED_TYPES, ("SA", "MS"))
        self.assertEqual(record()["graded_types"], ["SA", "MS"])
        self.assertEqual((C.EPS_CONV, C.R_MAX, C.CAUSE), (0.01, 0.8, "CONVERGENCE"))

    def test_an_entry_failing_on_ma_alone_is_built_with_ma_stamped_not_converged(self):
        rec = record(failing=("MA",))
        self.assertFalse(rec["types"]["MA"]["converged"])
        self.assertEqual(rec["refused_types"], [])
        self.assertEqual(rec["not_converged_ungraded"], ["MA"])
        self.assertEqual(C.decide(rec, 0), ("BUILT", None))
        stamp = stamps.convergence_field(rec)
        self.assertEqual(
            stamp["Types"]["MA"]["Converged"], False, "MA's record is stamped not converged"
        )
        self.assertEqual(stamp["Types"]["MA"]["Graded"], False)
        self.assertAlmostEqual(stamp["Types"]["MA"]["BConv"], 0.011, delta=1e-12)
        self.assertEqual(stamp["NotConvergedUngraded"], ["MA"])
        self.assertEqual(json.loads(json.dumps(stamp)), stamp)

    def test_an_entry_failing_on_sa_or_ms_is_retried_once_then_not_built(self):
        for failing in (("SA",), ("MS",), ("SA", "MA"), ("SA", "MS", "MA")):
            rec = record(failing=failing)
            with self.subTest(failing=failing):
                self.assertEqual(
                    rec["refused_types"], [t for t in ("SA", "MS") if t in failing]
                )
                self.assertEqual(C.decide(rec, 0), ("RETRY", None))
                self.assertEqual(C.decide(rec, 1), ("NOT BUILT", "CONVERGENCE"))
        with self.assertRaises(ValueError):
            C.decide(record(failing=("SA",)), 2)
        self.assertEqual(C.decide(record(), 1), ("BUILT", None))

    def test_grading_ma_would_be_a_change_of_the_one_place(self):
        with mock.patch.object(C, "GRADED_TYPES", ("SA", "MS", "MA")):
            rec = record(failing=("MA",))
        self.assertEqual(C.decide(rec, 0), ("RETRY", None))

    def test_the_retry_halves_every_level_and_the_record_checks_its_inputs(self):
        self.assertEqual(C.retry_levels([0.002, 0.001]), [0.001, 0.0005])
        e = {t: geometric(0.5, 0.004) for t in ("SA", "MS", "MA")}
        with self.assertRaises(ValueError):
            C.model_record({t: e[t] for t in ("SA", "MS")}, 4, 0.001, 0.002)
        with self.assertRaises(ValueError):
            C.model_record(e, 4, 0.001, 0.004)
        for bad in (0.0, -0.01, float("nan")):
            with self.assertRaises(ValueError):
                C.model_record(e, 4, 0.001, 0.002, eps_conv=bad)
        rec = C.model_record(e, 4, 0.001, 0.002, eps_conv=0.005)
        self.assertEqual((rec["orders"], rec["eps_conv"]), ([3, 4, 5], 0.005))
        self.assertEqual(stamps.convergence_bar(rec)["EpsConv"], 0.005)


class StoredRecordsTest(unittest.TestCase):
    """T-N: the five records of lane idv2-p10ae and its retry read through limit/'s record.

    The stored files hold each type's SUMMED energies (orders 3 / 4 / 5 at the finest level
    and order 4 at the coarser one) and the per-drive delta, r, b_conv derived from energies
    that were not kept: the summed form is re-made from its energies, the per-drive refusals
    from the stored numbers."""

    def load(self, name):
        return json.loads((FIXTURES / ("conv-%s.json" % name)).read_text())

    def summed(self, conv):
        return {
            t: [np.array([x]) for x in conv["types"][t]["summed_values"]]
            for t in conv["types"]
        }

    def test_the_summed_form_is_remade_to_1e_12(self):
        for name in STORED + ("retry-rep000-F",):
            conv = self.load(name)
            for t, e in self.summed(conv).items():
                got, want = C.probe_record(*e, 0.01), conv["types"][t]["summed"]
                with self.subTest(name=name, t=t):
                    for k in ("delta", "r", "b_conv", "h_move"):
                        self.assertAlmostEqual(
                            got[k][0], want[k][0], delta=1e-12 * abs(want[k][0])
                        )
                    self.assertEqual(got["refused"], want["refused"])

    def test_the_per_drive_refusals_follow_the_rule(self):
        for name in STORED + ("retry-rep000-F",):
            conv = self.load(name)
            for t in conv["types"]:
                per = conv["types"][t]["per_drive"]
                got = C.refused(per["r"], per["b_conv"], 0.01)
                with self.subTest(name=name, t=t):
                    self.assertEqual(got.tolist(), per["refused"])
                    self.assertEqual(int(got.sum()), per["n_refused"])

    def test_ma_is_refused_on_five_of_five_and_every_model_is_built(self):
        verdicts = {}
        for name in STORED:
            rec = C.model_record(self.summed(self.load(name)), 4, 0.001, 0.002)
            verdicts[name] = {t: rec["types"][t]["converged"] for t in ("SA", "MS", "MA")}
            b = rec["types"]["MA"]["summed"]["b_conv"][0]
            with self.subTest(name=name):
                self.assertTrue(0.0121 <= b <= 0.0160, b)
                self.assertEqual(C.decide(rec, 0), ("BUILT", None))
                with mock.patch.object(C, "GRADED_TYPES", ("SA", "MS", "MA")):
                    rec_all = C.model_record(self.summed(self.load(name)), 4, 0.001, 0.002)
                self.assertEqual(C.decide(rec_all, 0), ("RETRY", None))
        self.assertEqual(sum(v["SA"] for v in verdicts.values()), 5)
        self.assertEqual(sum(v["MS"] for v in verdicts.values()), 5)
        self.assertEqual(sum(v["MA"] for v in verdicts.values()), 0)
        retry = C.model_record(self.summed(self.load("retry-rep000-F")), 4, 0.0005, 0.001)
        self.assertTrue(retry["types"]["MA"]["converged"])
        self.assertAlmostEqual(
            retry["types"]["MA"]["summed"]["b_conv"][0], 0.0094, delta=1e-4
        )


if __name__ == "__main__":
    unittest.main()
