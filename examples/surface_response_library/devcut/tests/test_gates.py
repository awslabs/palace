# Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
# SPDX-License-Identifier: Apache-2.0
"""The gates on synthetic structured meshes (design note P10b+c 4.2-4.3, the test plan's planted faults): G1 refuses an
inverted tetrahedron; G5 counts the conductors and refuses a cut whose metal piece was dropped (M1); G7 reads the near-edge
size at R against the 1.12-R bar, a coarse plane fails it, and the bar set to 0.5 R fails a mesh that passes (M3)."""
import os
import sys
import unittest
from types import SimpleNamespace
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


def gap_floor(width, n):
    """a trench floor at z = 0 across a gap of WIDTH um on the ray y = 0: cells of WIDTH / N along it (the last one
    shorter), each two triangles, one with its edge on the ray (the chord the gate reads)."""
    xs = list(np.arange(0.0, width, width / n)) + [width]
    X, T = [], []
    for a, b in zip(xs[:-1], xs[1:]):
        k = len(X)
        X += [(a, 0.0, 0.0), (b, 0.0, 0.0), (a, 1.0, 0.0), (b, 1.0, 0.0)]
        T += [(k, k + 1, k + 2), (k + 1, k + 3, k + 2)]
    return SimpleNamespace(xyz=np.array(X), tri=np.array(T), trit=np.full(len(T), 6))


class TestG4(unittest.TestCase):
    def test_2_4_elements_across_fail_and_2_5_pass(self):  # MINOR-3: the bar is 2.5 (a review survivor: 2.0)
        for n, want in ((2.4, False), (2.5, True), (3.0, True)):
            got, width, k = gates.gap_elements(gap_floor(1.0, n), [6], 0.0, [[0.0, 0.0], [1.0, 0.0]])
            self.assertAlmostEqual(got, n, places=9)
            self.assertEqual(gates.g4_pass(got, got), want, n)
        self.assertFalse(gates.g4_pass(3.0, 2.4))
        self.assertFalse(gates.g4_pass(None, 3.0))
        self.assertEqual(gates.bars()["G4_gap_elements"], 2.5)


class TestWallExtent(unittest.TestCase):
    """WALL-EXTENT (P10BC-R91, R98, R100): the wall bound's outcome read from the thick mesh's wall triangles: BOTH extents
    (along z, a tall diagonal counting; the larger along x or y) against WALL_DZ_MAX_R x R within the stated margin, the failed
    reading named; any direction recorded; off with NaN."""

    R = 1.9

    def mesh(self, h, w=0.5):
        """a wall quad (x 0..w, z 0..h) split into two triangles on attribute 3 and a big triangle elsewhere (attr 9)."""
        xyz = np.array([[0, 0, 0], [w, 0, 0], [w, 0, h], [0, 0, h], [0, 5, 0], [0, 5, 50]], float)
        return SimpleNamespace(xyz=xyz, tri=np.array([[0, 1, 2], [0, 2, 3], [0, 4, 5]]), trit=np.array([3, 3, 9]))

    MAN = {"attributes": {"exterior_boundary": {"attribute": 3}, "metal_air": {"attribute": 9}}}

    def test_the_bound_at_one_r_with_its_margin(self):
        ok = gates.wall_bound(self.mesh(1.9), self.MAN, self.R, 1.0)
        self.assertTrue(ok["pass"])
        self.assertAlmostEqual(ok["longest_z_R"], 1.0, places=12)
        self.assertAlmostEqual(ok["longest_any_R"], np.hypot(1.9, 0.5) / 1.9, places=12)   # the diagonal, recorded
        self.assertEqual((ok["bound_R"], ok["triangles"]), (1.0, 2))               # the other surface not read
        self.assertTrue(gates.wall_bound(self.mesh(1.9 * (1 + 0.5e-6)), self.MAN, self.R, 1.0)["pass"])
        self.assertFalse(gates.wall_bound(self.mesh(1.9 * (1 + 2e-6)), self.MAN, self.R, 1.0)["pass"])
        self.assertFalse(gates.wall_bound(self.mesh(5.0, w=10.0), self.MAN, self.R, 1.0)["pass"])   # a flat-ish tall one
        off = gates.wall_bound(self.mesh(5.0), self.MAN, self.R, float("nan"))
        self.assertEqual((off["pass"], off["bound_R"], off["failed_extents"]), (True, None, []))

    def test_both_extents_one_float_either_side_of_the_bound(self):   # P10BC-R100 (1): lateral and top / bottom faces
        lim = 1.0 * self.R * (1.0 + gates.WALL_EXTENT_MARGIN)
        below, above = np.nextafter(lim, 0.0), np.nextafter(lim, np.inf)
        for h, want in ((below, []), (lim, []), (above, ["z"])):            # a lateral triangle, its height
            m = SimpleNamespace(xyz=np.array([[0, 0, 0], [0.5, 0, 0], [0, 0, h]]), tri=np.array([[0, 1, 2]]),
                                trit=np.array([3]))
            g = gates.wall_bound(m, self.MAN, self.R, 1.0)
            self.assertEqual((g["failed_extents"], g["pass"]), (want, not want))
        for a, want in ((below, []), (lim, []), (above, ["axis_xy"])):     # a top-face triangle: x, then y
            for xyz in ([[0, 0, 3], [a, 0, 3], [0, 0.4, 3]], [[0, 0, 3], [0.4, 0, 3], [0, a, 3]]):
                m = SimpleNamespace(xyz=np.array(xyz), tri=np.array([[0, 1, 2]]), trit=np.array([3]))
                g = gates.wall_bound(m, self.MAN, self.R, 1.0)
                self.assertEqual((g["failed_extents"], g["pass"], g["longest_z_R"]), (want, not want, 0.0))
                self.assertEqual(g["axis_xy_R"], a / self.R)
        m = SimpleNamespace(xyz=np.array([[0, 0, 0], [above, 0, 0], [0, 0, above]]), tri=np.array([[0, 1, 2]]),
                            trit=np.array([3]))
        self.assertEqual(gates.wall_bound(m, self.MAN, self.R, 1.0)["failed_extents"], ["z", "axis_xy"])

    def test_a_wall_with_no_tagged_triangle_fails_the_bound(self):   # P10BC-R97 (3), MINOR-1
        none = {"attributes": {"exterior_boundary": {"attribute": 7}, "metal_air": {"attribute": 9}}}
        g = gates.wall_bound(self.mesh(1.0), none, self.R, 1.0)
        self.assertEqual((g["pass"], g["cause"], g["triangles"]), (False, "no wall triangles", 0))
        self.assertTrue(gates.wall_bound(self.mesh(1.0), none, self.R, float("nan"))["pass"])   # off: nothing read
        self.assertNotIn("cause", gates.wall_bound(self.mesh(1.0), self.MAN, self.R, 1.0))        # a passing record as before

    def test_the_gate_ends_an_attempt_by_its_word(self):
        self.assertEqual(gates.GATE_NAMES[-1], "WALL-EXTENT")
        self.assertEqual((gates.WALL_EXTENT_MARGIN, gates.WALL_NAMES), (1e-6, ("exterior_boundary", "substrate_backside")))
        from devcut import drive
        self.assertEqual(gates.WALL_NAMES, drive.WALL_NAMES)   # the gate reads the drive set's own wall

    def test_the_build_record_carries_both_numbers(self):
        import json
        import tempfile
        from devcut import build
        with tempfile.TemporaryDirectory() as d:
            with open(os.path.join(d, "gates-base.json"), "w") as f:
                json.dump({"G8": {"thick_tets": 7}, "WALL-EXTENT": {"longest_z_R": 0.97, "axis_xy_R": 0.8, "longest_any_R": 1.4,
                                                            "failed_extents": [], "pass": True}}, f)
            self.assertEqual(build.readings(d, "base")["wall"], {"longest_z_R": 0.97, "axis_xy_R": 0.8, "longest_any_R": 1.4,
                                                                  "failed_extents": []})


if __name__ == "__main__":
    unittest.main()
