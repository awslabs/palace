# Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
# SPDX-License-Identifier: Apache-2.0

"""The bound of the R9 check from the digits its inputs were written with (store.served_floor,
store.floor_reader, store.check_rows; rulings P10S-R2, R4: the p10s review's MAJOR-1 and MINOR-1).
Synthetic sections only."""

import os
import shutil
import tempfile
import unittest

import numpy as np

from limit import exponents as LE
from sections2d import build as B
from sections2d import drive as DV
from sections2d import smp as S
from sections2d import store as ST
from sections2d.tests.test_build import chip
from sections2d.tests.test_smp import as_raw
from sections2d.tests.test_store import LIBRARY, REC, make_work

LV = [0.002, 0.001]  # the stamped levels (um), coarse to fine
K = 8


def section(kappa=0.0):
    """(smp, the build record's fields served_floor reads, the library's limit field)."""
    smp = chip() if kappa == 0.0 else S.canonical(dict(as_raw(chip()), kappa=kappa))
    nl = len(DV.group_order(smp)) - 1
    rec = {"stamped_levels_um": LV, "n_lift": nl, "K": K, "attempts": [{"legs": [{"solves": [{"order": 4}]}]}]}
    return smp, rec, ST.limit_field("THEORY", LV, LE.exponents(S.process(smp)))


def build_arrays(smp, rec, Q_by_level):
    """build.npz's arrays of a section whose every Type and level has the drives' matrix Q (in the
    stored rows' order) and the checks' rows consistent with it; the served arrays = the finest."""
    nl, nd = rec["n_lift"], rec["n_lift"] + K
    perm = DV.stored_rows(smp, dict.fromkeys(g for g in DV.group_order(smp) if g != smp["reference"]), K)
    inv, C = np.argsort(perm), DV.check_weights(nl, K)
    arr = {"xy": np.zeros((4, 2)), "s": np.arange(4.0), "group": -np.ones(4, int), "L": np.zeros((4, nl)),
           "Z": np.zeros((4, K)), "w": np.ones(K)}
    for (name, h), Qs in Q_by_level.items():
        Qb = Qs[np.ix_(inv, inv)]  # the build's order of the drives
        X = np.zeros((2, 2 + nd))
        X[:, 2:] = (C @ Qs)[:, inv]
        X[0, 0], X[1, 1] = (c @ Qs @ c for c in C)
        arr[B.array_name(name, "thick", h, 4)], arr[B.array_name(name + "#check", "thick", h, 4)] = Qb, X
        if h == LV[-1]:
            arr[name + "@served"], arr[name + "#check@served"] = Qb, X
    return arr


def cancelling(nd, ratio):
    """A drives' matrix whose CHECK2 energy cancels so that its 13-digit bound on the served
    arrays alone is ratio x its bar."""
    c1 = DV.check_weights(nd - K, K)[1]
    u = np.arange(1.0, nd + 1) - (np.arange(1.0, nd + 1) @ c1) / (c1 @ c1) * c1  # u . c1 = 0
    big = 1e-12 * np.outer(u, u)
    b0 = np.abs(c1) @ ST.written_half_unit(big, 13) @ np.abs(c1)
    return big + b0 / (ratio * 1e-9 * (c1 @ c1)) * np.eye(nd)  # c1^T Q c1 = d |c1|^2


class ServedFloorTest(unittest.TestCase):
    def setUp(self):
        self.smp, self.rec, self.limit = section()
        self.nd = self.rec["n_lift"] + K

    def arrays(self, Q):
        arr = build_arrays(self.smp, self.rec, {(t, h): Q for t in ST.TYPES for h in LV})
        A = ST.entry_arrays(arr, self.smp, DV.group_order(self.smp), self.rec["n_lift"], True)
        return arr, A

    def test_the_limit_s_weights_are_read_by_serving_unit_levels(self):
        a = LE.exponents(S.process(self.smp))["MS"]
        w = ST.limit_weights(self.limit, LV)["MS"]
        self.assertEqual(len(w), 2)
        self.assertAlmostEqual(w[0], -1.0 / (2.0**a - 1.0), 12)
        self.assertAlmostEqual(w[1], 1.0 + 1.0 / (2.0**a - 1.0), 12)
        self.assertEqual(ST.limit_weights({"form": "NONE", "exponents": None}, LV)["SA"], [0.0, 1.0])

    def test_a_served_bound_below_the_bar_and_a_propagated_one_above_reads_check_floor(self):
        arr, A = self.arrays(cancelling(self.nd, 0.5))
        A["QC_s0_MS"] = A["QC_s0_MS"] * np.array([1.0, 1.0 + 5e-9])  # CHECK2 off by 5 x the bar
        served = {t: tuple(ST.written_half_unit(A["%s_s0_%s" % (a, t)], 13) for a in ("Q", "QC", "QX")) for t in ST.TYPES}
        floor_of = ST.floor_reader(arr, self.rec, self.smp, self.limit, lambda h, tag: 13)
        c, bar = np.abs(A["C"][1]), 1e-9 * abs(A["QC_s0_MS"][1])
        HQ, HQC, _ = floor_of("MS")
        self.assertLess((c @ served["MS"][0] @ c + served["MS"][1][1]) / bar, 1.0)  # the old bound: 0.5
        self.assertGreater((c @ HQ @ c + HQC[1]) / bar, 1.0)  # sum_l |w_l| of it: about 2
        self.assertEqual(ST.check_rows(A, lambda t: served[t]), "CHECK")
        self.assertEqual(ST.check_rows(A, floor_of), "CHECK-FLOOR")
        self.assertEqual(ST.check_rows(A), "CHECK")  # no floor known: decidable

    def test_every_type_and_row_is_read_one_decidable_failure_reads_check(self):  # MINOR-1
        arr, A = self.arrays(cancelling(self.nd, 0.5))
        floor_of = ST.floor_reader(arr, self.rec, self.smp, self.limit, lambda h, tag: 13)
        A["QC_s0_MS"] = A["QC_s0_MS"] * np.array([1.0, 1.0 + 5e-9])  # at its floor
        self.assertEqual(ST.check_rows(A, floor_of), "CHECK-FLOOR")
        A["QC_s0_MA"] = A["QC_s0_MA"] * np.array([1.0 + 5e-9, 1.0])  # CHECK: no cancellation, decidable
        self.assertEqual(ST.check_rows(A, floor_of), "CHECK")

    def test_a_curved_section_s_bound_is_of_the_values_as_written_not_of_their_per_length(self):
        smp, rec, limit = section(kappa=0.05)  # r_e 20 um: stored = written / (2 pi r_e)
        nd, f = rec["n_lift"] + K, B.AX.per_length(smp, {"f": 1.0})["f"]
        arr = build_arrays(smp, rec, {(t, h): 9.9e-20 * np.eye(nd) for t in ST.TYPES for h in LV})
        got = ST.served_floor(arr, rec, smp, limit, lambda h, tag: 13)["SA@served"]
        w = sum(abs(x) for x in ST.limit_weights(limit, LV)["SA"])
        np.testing.assert_allclose(got, w * f * ST.written_half_unit(arr["SA@served"] / f, 13), rtol=1e-14)
        self.assertAlmostEqual(got[0, 0] / (w * ST.written_half_unit(9.9e-20, 13)), 7.96, 2)  # 1.24e-17 written
        g17 = ST.served_floor(arr, rec, smp, limit, lambda h, tag: 17)["SA@served"][0, 0]
        self.assertAlmostEqual(g17 / got[0, 0] * 1e4, 1.0, 12)  # 17 digits: 4 orders below


def table(digits, values):
    """A response table's bytes (Palace's columns, two of six) with its values written at digits."""
    head = "interface,edge,R (m),basis_i,basis_j,Q_ij (J),Q_total_ij (J)\n"
    rows = ("1,1,1.9e-06,%d,%d,%+.*e,%+.*e\n" % (k, k, digits - 1, v, digits - 1, v) for k, v in enumerate(values, 1))
    return (head + "".join(rows)).encode()


class TableDigitsTest(unittest.TestCase):
    """The digits are read from the leg's own table, not a constant: right on an image whose Palace
    writes 13 digits and on one that writes 17."""

    def test_the_digits_are_the_leg_s_own_table_s_13_or_17(self):
        vals = [3.035013853660e-20, -1.0e-21, 0.0]
        self.assertEqual(ST.table_digits(table(13, vals)), 13)
        self.assertEqual(ST.table_digits(table(17, vals)), 17)
        short = b"basis_i,basis_j,Q_total_ij (J)\n1,1,0.5\n1,2,0.10000000000000001\n"  # %.17g: zeros stripped
        self.assertEqual(ST.table_digits(short), 17)
        with self.assertRaisesRegex(ValueError, "DIGITS"):
            ST.table_digits(table(13, [0.0]))

    def test_one_cancelling_reading_is_at_its_floor_under_13_digit_tables_and_decidable_under_17(self):
        smp, rec, limit = section()
        arr = build_arrays(smp, rec, {(t, h): cancelling(rec["n_lift"] + K, 0.5) for t in ST.TYPES for h in LV})
        A = ST.entry_arrays(arr, smp, DV.group_order(smp), rec["n_lift"], True)
        A["QC_s0_MS"] = A["QC_s0_MS"] * np.array([1.0, 1.0 + 5e-9])  # CHECK2 off by 5 x the bar
        for d, want in ((13, "CHECK-FLOOR"), (17, "CHECK")):
            with self.subTest(digits=d):
                tags = {"legs/%g/%s/surface-response-matrix.csv" % (h, B.leg_tag("thick", h, 4)) for h in LV}
                digits = ST.record_digits({n: table(d, [1.0, 2.0]) for n in tags}.__getitem__)
                self.assertEqual(ST.check_rows(A, ST.floor_reader(arr, rec, smp, limit, digits)), want)


class WriterFloorTest(unittest.TestCase):
    """The writer reads each level's digits from the build's own records (planted Palace)."""

    @classmethod
    def setUpClass(cls):
        cls.tmp = tempfile.mkdtemp(prefix="sections2d-floor-")

    @classmethod
    def tearDownClass(cls):
        shutil.rmtree(cls.tmp)

    def test_four_digit_tables_read_check_floor_and_a_planted_failure_on_17_digit_ones_check(self):
        coarse = make_work(self.tmp, "w4", chip(), {"FAKE_PALACE_DIGITS": "4"})
        line, row = ST.write_build(os.path.join(self.tmp, "s4"), coarse, LIBRARY, rank=0, station=REC)
        self.assertEqual((line.split()[1], line[-13:], row), ("REFUSED-INPUT", "(CHECK-FLOOR)", None), line)
        fine = make_work(self.tmp, "w17", chip())
        path = os.path.join(fine, "build.npz")
        arr = dict(np.load(path))
        arr["MS#check@served"][1, 1] *= 1.0 + 5e-9  # CHECK2's served energy off by 5 x the bar
        np.savez(path, **arr)
        line, row = ST.write_build(os.path.join(self.tmp, "s17"), fine, LIBRARY, rank=0, station=REC)
        self.assertEqual((line.split()[1], line[-7:], row), ("REFUSED-INPUT", "(CHECK)", None), line)
