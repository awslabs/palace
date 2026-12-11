# Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
# SPDX-License-Identifier: Apache-2.0
"""BF-R4 (2): THE CLOSED SHELL'S FLOOD FOLLOWS ITS COMPONENT WHATEVER ITS EXTENT. A closed one-conductor shell that
leaves the cut's first crop is followed (devcut.shells.follow: the crop doubled while a component of the cut's crop is
open only at its rim) and listed; the gate exempts it beyond the search region only where its plan footprint clipped to
the final box is the model's bumps' there (footprint_equal, within G6b's bar). On hand-made block meshes (cubes in six
tetrahedra, 12 a side) and on G6 with the locators' stand-ins of test_shells."""
import os
import sys
import unittest

import numpy as np
from shapely.geometry import Polygon

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__)))))
from devcut import gates, localdev, shells  # noqa: E402
from devcut.tests.test_shells import N_IN, SHELL, block_faces, device, g6, grid  # noqa: E402

BOX, Z = (0.0, 0.0, 3.0, 3.0), (0.0, 3.0)   # the final box; the search region reaches 4.5 (first crop 6.36)


def square(x0, y0, x1, y1):
    return Polygon([(x0, y0), (x1, y0), (x1, y1), (x0, y1)])


class FollowAndFootprint(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.X, cls.T = grid(12)

    def cut(self, pec):
        """the cut about the origin (frame I), its crop 3.0 um; the widest region = the final one."""
        return shells.closed_shells(device(self.X, self.T, pec), np.zeros(2), np.eye(2), 3.0, *shells.search_region(BOX, Z))

    def held(self, lo, hi):
        """the cut's crop elements (device.npz's indices: plan box distance 3.0 at most) whose centroid lies in (lo, hi)."""
        C = self.X[self.T].mean(1)
        near = np.flatnonzero(np.hypot(*np.maximum(self.X[self.T][:, :, :2].min(1), 0.0).T) <= 3.0)
        return np.flatnonzero(np.all((C[near] > lo) & (C[near] < hi), axis=1)).tolist()

    def test_a_shell_beyond_the_first_crop_is_followed_and_listed(self):
        sh = self.cut(block_faces(self.X, self.T, 2, 9))   # reaches 9 > 6.36: open at the first crop's rim only
        self.assertGreater(float(sh["crop_rc_um"]), 6.37)
        self.assertEqual((sh["tet"].tolist(), sh["lo"].tolist(), sh["hi"].tolist()),
                         (self.held(2, 9), [[2.0] * 3], [[9.0] * 3]))

    def test_the_bumps_footprint_equal_in_the_box_exempts_it_and_nothing_else_does(self):
        sh = self.cut(block_faces(self.X, self.T, 2, 9))
        tets, ins = np.arange(len(self.T)), self.held(2, 9)
        for bumps, want in ((None, []), ([square(2, 2, 9, 9)], ins), ([square(2, 2, 3, 3)], ins),
                            ([square(2.01, 2, 9, 9)], []), ([square(2, 2, 9, 9.5), square(0, 0, 0.5, 0.5)], ins),
                            ([square(0, 0, 1, 1)], [])):
            got = shells.exempt(sh, tets, BOX, Z, bumps, gates.MOVE_TOL)[0]
            self.assertEqual(np.flatnonzero(got).tolist(), want, bumps)

    def test_a_shell_open_far_beyond_the_crop_or_of_two_conductors_is_not_listed(self):
        cup = block_faces(self.X, self.T, 2, 11, skip=lambda c: abs(c[0] - 11.0) < 1e-9)   # open to the device's end
        two = np.vstack([block_faces(self.X, self.T, 2, 9), block_faces(self.X, self.T, 4, 6)])  # held space: two bodies
        self.assertIsNone(self.cut(cup))
        sh = self.cut(two)
        self.assertTrue(sh is None or not shells.exempt(sh, np.arange(len(self.T)), BOX, Z, [square(2, 2, 9, 9)],
                                                         gates.MOVE_TOL)[0].any())

    def test_a_shell_inside_the_first_crop_is_listed_as_before(self):
        sh = self.cut(block_faces(self.X, self.T, 1, 3))
        self.assertEqual((float(sh["crop_rc_um"]), int(shells.exempt(sh, np.arange(len(self.T)), BOX, Z)[0].sum())),
                         (float(np.hypot(4.5, 4.5)), 2 * 2 * 2 * 6))

    def test_a_crop_face_is_open_in_the_device_only_on_the_devices_own_boundary(self):
        dev = device(self.X, self.T, np.zeros((0, 3), np.int64))
        near = localdev.box_dist(*dev.box["tet"], np.zeros(2))
        big, used = localdev.local_device(dev, np.zeros(2), np.eye(2), 5.0)
        bigk = np.flatnonzero(near <= 5.0)
        fe = np.flatnonzero(shells.components(big["X"], big["tet"], big["metal_tri"], big["bump_tri"])[5])
        diag = np.hypot(*(dev.box["tet"][1] - dev.box["tet"][0]).T)
        got = shells.open_in_device(dev, used, big["tet"], fe, near, near[bigk[fe // 4]] + diag[bigk[fe // 4]], 5.0)
        V = self.X[used[np.asarray(big["tet"], np.int64)[fe // 4][np.arange(len(fe))[:, None], shells.FACES[fe % 4]]]]
        skin = np.any(np.all((V == 0.0) | (V == 12.0), axis=1), axis=1)   # the face on one of the grid's six sides
        self.assertEqual((got.tolist(), int(got.sum()) > 0, int((~got).sum()) > 0), (skin.tolist(), True, True))

    def test_a_space_meeting_two_of_the_devices_conductors_is_not_followed(self):
        inner, outer = block_faces(self.X, self.T, 1, 3), block_faces(self.X, self.T, 0, 12)   # outer: the device's skin
        dev = device(self.X, self.T, np.vstack([inner, outer]))
        dev["metal_comp"] = np.repeat([0, 1], [len(inner), len(outer)]).astype(np.int64)   # two pieces of the device
        sh = shells.closed_shells(dev, np.zeros(2), np.eye(2), 3.0, *shells.search_region(BOX, Z))
        self.assertEqual((float(sh["crop_rc_um"]), len(sh["lo"])), (float(np.hypot(4.5, 4.5)), 1))   # the space between: never


class G6ShellBeyondTheRegion(unittest.TestCase):
    """G6 itself (the stand-ins of test_shells: the shell |p| < 1.5 about the plane, the final box -5 .. 5): a shell
    reaching beyond the final region (to -12) passes by the model's bump footprint, and fails by any other."""

    def g6(self, foot):
        sh = dict(SHELL, lo=np.full((1, 3), -12.0), foot_tri=np.array([[[-1.5, -1.5], [1.5, -1.5], [1.5, 1.5]],
                                                                        [[-1.5, -1.5], [1.5, 1.5], [-1.5, 1.5]]]),
                  foot_comp=np.zeros(2, np.int64))
        return g6(sh, bumps=[{"Footprint": foot}])

    def test_the_footprint_decides(self):
        r = self.g6([[-1.5, -1.5], [1.5, -1.5], [1.5, 1.5], [-1.5, 1.5]])
        self.assertEqual((r["pass"], r["shell_exempt"]["probes"]), (True, N_IN))
        r = self.g6([[-1.5, -1.5], [1.6, -1.5], [1.6, 1.5], [-1.5, 1.5]])
        self.assertEqual((r["pass"], r["mismatch"]), (False, {"thin": N_IN, "thick": N_IN}))


if __name__ == "__main__":
    unittest.main()
