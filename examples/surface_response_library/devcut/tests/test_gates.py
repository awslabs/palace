# Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
# SPDX-License-Identifier: Apache-2.0
"""The gates on synthetic structured meshes (design note P10b+c 4.2-4.3, the test plan's planted faults): G1 refuses an
inverted tetrahedron; G5 counts the conductors and refuses a cut whose metal piece was dropped (M1); G7 reads the near-edge
size at R against the 1.12-R bar, a coarse plane fails it, and the bar set to 0.5 R fails a mesh that passes (M3)."""
import os
import sys
import unittest
from unittest import mock

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__)))))
from devcut import conductors, gates  # noqa: E402
from devcut.tests import synth_tets  # noqa: E402

A, B = synth_tets.cells(1, 3, 1, 3), synth_tets.cells(5, 7, 1, 3)  # two metal sheets, 1 um apart


class TestG1(unittest.TestCase):
    def test_a_good_mesh_passes_and_an_inverted_tetrahedron_fails(self):
        m = synth_tets.box(8, 4, 4, 0.5, -1.0, {})
        q, _ = gates.quality(m)
        self.assertEqual(q["inverted"], 0)
        self.assertTrue(q["pass"])
        m.tet[0] = m.tet[0][[0, 2, 1, 3]]
        q, _ = gates.quality(m)
        self.assertEqual(q["inverted"], 1)
        self.assertFalse(q["pass"])


class TestG5(unittest.TestCase):
    def test_two_sheets_are_two_conductors(self):
        s = conductors.side(synth_tets.box(8, 4, 4, 0.5, -1.0, {10: A, 11: B}), {10: "Ground", 11: "Terminal 1"})
        self.assertEqual((s["pieces"], s["conductors"]), (2, 2))

    def test_m1_a_dropped_piece_fails_the_pair(self):
        full = conductors.side(synth_tets.box(8, 4, 4, 0.5, -1.0, {10: A, 11: B}), {10: "Ground", 11: "Terminal 1"})
        dropped = conductors.side(synth_tets.box(8, 4, 4, 0.5, -1.0, {10: A}), {10: "Ground"})
        self.assertEqual(conductors.check_pair(full, full), ("PASS", []))
        verdict, diffs = conductors.check_pair(full, dropped)
        self.assertEqual(verdict, "FAIL")
        self.assertTrue(diffs[0].startswith("conductors: A 2, B 1"))


def g7(h, R=1.0):
    """G7 on a plane of flat triangles of grid size h (longest edge h sqrt 2), the claim along y = 2 for x in [1, 7]."""
    nx, ny = int(round(8 / h)), int(round(4 / h))
    m = synth_tets.box(nx, ny, 1, h, 0.0, {7: synth_tets.cells(0, nx, 0, ny)})
    facts = {"claim_pts": [[x, 2.0, 0.0] for x in np.arange(1.0, 7.0001, 0.05)], "box": [0.0, 0.0, 8.0, 4.0]}
    return gates.surface_size_at_R(facts, None, {"thick": m}, R)["thick"]


class TestG7(unittest.TestCase):
    def test_the_bar_is_1_12_R_and_no_variable_changes_it(self):
        self.assertEqual(gates.G7_BAR_R, 1.12)
        self.assertEqual(gates.bars()["G7_declared_R_print_only"], 0.5)

    def test_a_fine_plane_passes_and_a_coarse_one_fails(self):
        fine, coarse = g7(0.5), g7(1.0)
        self.assertAlmostEqual(fine["h_max_over_R"], 0.5 * np.sqrt(2.0), places=12)
        self.assertTrue(fine["pass"])
        self.assertFalse(fine["pass_declared"])  # above 0.5 R: printed only, the verdict is the 1.12-R bar's
        self.assertFalse(coarse["pass"])

    def test_m3_the_bar_set_to_half_R_fails_the_fine_plane(self):
        with mock.patch.object(gates, "G7_BAR_R", 0.5):
            self.assertFalse(g7(0.5)["pass"])


if __name__ == "__main__":
    unittest.main()
