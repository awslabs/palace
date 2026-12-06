# Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
# SPDX-License-Identifier: Apache-2.0

import json
import os
import tempfile
import unittest

import numpy as np

from sections2d import build as B
from sections2d import config2d as CF
from sections2d import drive as DV
from sections2d import palace_run as PR

FIXTURES = os.path.join(os.path.dirname(__file__), "fixtures")


def stored_configs():
    with open(os.path.join(FIXTURES, "configs.jsonl")) as f:
        return [json.loads(line) for line in f]


def perimeter_s(kn, p):
    """The perimeter coordinate of wall points (the inverse of drive.perimeter_xy)."""
    a, x, y = kn["perimeter"] / 8, p[:, 0], p[:, 1]
    right, top = np.isclose(x, a) & (y < a), np.isclose(y, a) & (x > -a)
    s = np.where(right, 3 * a + y, np.where(top, 5 * a - x, 7 * a - y))
    return np.where(np.isclose(y, -a) & (x < a), x + a, s)


class DriveSetTest(unittest.TestCase):
    """The drive set of two stored models (key002-F: K 80, no lift; key012-F-x: K 160, a
    lift)."""

    def test_the_stored_drive_sets_are_remade(self):
        for row in stored_configs():
            with self.subTest(record=row["record"]):
                smp, d = row["smp"], row["drive"]
                kn = DV.knots(smp)
                self.assertEqual(
                    (len(kn["s"]), kn["group"].tolist()), (d["n_knots"], d["group"])
                )
                self.assertAlmostEqual(kn["s"].sum(), d["s_sum"], delta=1e-9 * d["s_sum"])
                Z, w = DV.modes(kn, d["K"])
                np.testing.assert_allclose(w, d["w"], rtol=1e-9)
                np.testing.assert_allclose(
                    np.abs(Z).sum(axis=0), d["Z_abs_colsum"], rtol=1e-8
                )
                np.testing.assert_allclose(
                    Z.sum(axis=0), d["Z_colsum"], rtol=1e-6, atol=1e-9
                )
                lift = DV.lifts(kn, smp)
                L = [lift[g].sum() for g in sorted(lift)]
                np.testing.assert_allclose(L, d["L_colsum"], rtol=1e-12)

    def test_modes_are_m_orthonormal_and_zero_on_the_contacts(self):
        smp = stored_configs()[1]["smp"]
        kn = DV.knots(smp)
        Z, _ = DV.modes(kn, 20)
        M, _ = DV.trace_fem(kn)
        np.testing.assert_allclose(Z.T @ M @ Z, np.eye(20), atol=1e-10)
        self.assertEqual(np.abs(Z[kn["group"] >= 0]).max(), 0.0)

    def test_a_lift_is_one_on_its_contacts_and_zero_on_the_others(self):
        smp = stored_configs()[1]["smp"]
        kn = DV.knots(smp)
        for g, v in DV.lifts(kn, smp).items():
            on = kn["group"] == g
            self.assertTrue(np.all(v[on] == 1.0))
            self.assertTrue(np.all(v[(kn["group"] >= 0) & ~on] == 0.0))
            self.assertTrue(np.all((v >= 0.0) & (v <= 1.0)))

    def test_the_projection_and_the_drive_vector_recover_a_trace_of_the_span(self):
        smp = stored_configs()[1]["smp"]
        kn = DV.knots(smp)
        lift, (Z, _) = DV.lifts(kn, smp), DV.modes(kn, 30)
        a = np.r_[[0.7] * len(lift), np.linspace(-1.0, 1.0, 30)]
        trace = DV.trace_of(kn, lift, Z, a)
        c = DV.l2_project(
            kn,
            lambda p: np.interp(perimeter_s(kn, p), kn["s"], trace, period=kn["perimeter"]),
        )
        np.testing.assert_allclose(c, trace, atol=1e-10)
        V = {g: 0.7 for g in lift}
        V[smp["reference"]] = 0.0
        np.testing.assert_allclose(DV.drive_vector(kn, lift, Z, V, 0.0, c), a, atol=1e-9)

    def test_the_drive_vector_is_taken_in_the_reference_gauge(self):
        # review MINOR-1: the reference conductor at V_ref = 2.5 V gives the same drive
        smp = stored_configs()[1]["smp"]
        kn = DV.knots(smp)
        lift, (Z, _) = DV.lifts(kn, smp), DV.modes(kn, 30)
        self.assertGreater(len(lift), 0)
        a = np.r_[[0.7] * len(lift), np.linspace(-1.0, 1.0, 30)]
        c = DV.trace_of(kn, lift, Z, a) + 2.5
        V = {g: 3.2 for g in lift}
        np.testing.assert_allclose(DV.drive_vector(kn, lift, Z, V, 2.5, c), a, atol=1e-9)


class ConfigTest(unittest.TestCase):
    def test_the_stored_configurations_are_remade(self):
        for row in stored_configs():
            with self.subTest(record=row["record"]):
                rec = {"attributes": row["attributes"]}
                src = [(p, g) for p, g in row["sources"]]
                cfg = CF.config(
                    row["smp"], rec, "<DIR>/thick-2nm.msh", src, "<DIR>/post-thick-2nm"
                )
                self.assertEqual(json.loads(json.dumps(cfg)), row["config"])

    def test_every_dielectric_entry_is_localized_without_the_per_segment_table(self):
        # surface-Q-edge-local.csv is no record of a section; Palace measures it once a
        # source unless SaveLocalEdgeEnergy is false (Palace's default is true).
        for row in stored_configs():
            with self.subTest(record=row["record"]):
                src = [(p, g) for p, g in row["sources"]]
                rec = {"attributes": row["attributes"]}
                cfg = CF.config(row["smp"], rec, "m.msh", src, "post")
                entries = cfg["Boundaries"]["Postprocessing"]["Dielectric"]
                self.assertEqual(sorted(e["Type"] for e in entries), ["MA", "MS", "SA"])
                for e in entries:
                    self.assertIs(e["SaveLocalEdgeEnergy"], False)
                    self.assertIs(e["LocalizeEdgeEnergy"], True)
                self.assertNotIn("surface-Q-edge-local.csv", B.RECORD_FILES)

    def test_a_trace_file_and_a_response_csv_are_read_back(self):
        kn = DV.knots(stored_configs()[0]["smp"])
        with tempfile.TemporaryDirectory() as tmp:
            p = os.path.join(tmp, "t.csv")
            DV.write_trace(p, kn, np.arange(len(kn["s"]), dtype=float))
            back = np.loadtxt(p, delimiter=",", skiprows=1)
            np.testing.assert_array_equal(back[:, :2], kn["xy"])
            self.assertEqual(back[-1, 3], len(kn["s"]) - 1)
            q = os.path.join(tmp, "m.csv")
            with open(q, "w") as f:
                f.write(
                    "interface, basis_i, basis_j,   Q_total_ij (J)\n"
                    "1,1,1,2.0\n1,1,2,0.5\n2,2,2,4.0\n"
                )
            m = PR.read_matrix(q, "Q_total_ij (J)", 2)
            np.testing.assert_array_equal(m[(1,)], [[2.0, 0.5], [0.5, 0.0]])
            self.assertEqual(m[(2,)][1, 1], 4.0)
            self.assertTrue(PR.ended_by_signal(139) and PR.ended_by_signal(-9))
            self.assertFalse(PR.ended_by_signal(1) or PR.ended_by_signal(0))


class CheckWeightsTest(unittest.TestCase):
    def test_the_modes_keep_F4_and_the_lifts_weigh_0_or_1(self):
        """F4's known answers (x 1024) at a mode row's index; SCH-R49's lift pairs (1, 1),
        (1, 0), (0, 1) by j mod 3; bit for bit the reference tool's C (the fixture's
        check_c); a check's trace is the weighted sum of the rows."""
        C = DV.check_weights(0, 8) * 1024
        self.assertEqual(C[0].tolist(), [265, -496, 727, -958, 421, -652, 883, -346])
        self.assertEqual(C[1].tolist(), [559, 982, -637, -292, 715, 370, -793, -448])
        C = DV.check_weights(4, 3)
        self.assertEqual(C[:, :4].T.tolist(), [[1, 1], [1, 0], [0, 1], [1, 1]])
        self.assertEqual(C[:, 4:].tolist(), DV.check_weights(0, 7)[:, 4:].tolist())
        import importlib.util

        path = os.path.join(os.path.dirname(__file__), "fixtures", "schema2_reference.py")
        spec = importlib.util.spec_from_file_location("schema2_ref_drive", path)
        ref = importlib.util.module_from_spec(spec)
        spec.loader.exec_module(ref)
        for nl, K in ((0, 80), (1, 80), (3, 160), (96, 160)):
            got, want = DV.check_weights(nl, K), ref.check_c(nl + K, nl)
            self.assertTrue(np.array_equal(got.view(np.uint64), want.view(np.uint64)))
        rows = np.arange(12.0).reshape(3, 4)
        np.testing.assert_array_equal(
            DV.check_trace([1.0, 0.0, -0.5], rows), rows[0] - 0.5 * rows[2]
        )


if __name__ == "__main__":
    unittest.main()
