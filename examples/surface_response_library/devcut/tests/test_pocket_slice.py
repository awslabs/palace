# Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
# SPDX-License-Identifier: Apache-2.0
"""THE POCKET'S SLICE OFF THE NODE LEVELS (devcut.window.pockets and off_node_levels, P10BC-R121 MINOR-4): a mesh vertex
exactly on the pocket slice (POCKET_SLICE_UM under an up-facing plane) left its star with fewer than 3 crossings a
tetrahedron, so the pocket's footprint lost the part of the section in that star (a hole; at the fixture's coarse star, a
notch from the wall; old and new alike). The slice now moves off the node levels by
the helper B13's die slice uses. The fixture: the Delaunay tetrahedra of a box pocket [0, 4] x [0, 4] x [-2, 0] um with ONE
interior node exactly at the slice; every section of the box is the square, the exact footprint."""
import os
import sys
import unittest
from unittest import mock

import numpy as np
from scipy.spatial import Delaunay
from shapely.geometry import box

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__)))))
from devcut import window  # noqa: E402

VACUUM = 7
CORNERS = [(x, y, z) for x in (0.0, 4.0) for y in (0.0, 4.0) for z in (-2.0, 0.0)]
ON_SLICE = (2.0, 2.0, 0.0 - window.POCKET_SLICE_UM)       # the node exactly on the slice
X = np.array(CORNERS + [ON_SLICE, (1.0, 3.0, -1.0), (3.0, 1.0, -1.5)])
TETS = Delaunay(X).simplices


def pocket():
    dev = dict(tet=TETS, tett=np.full(len(TETS), VACUUM))
    return window.pockets(dev, X, box(-1.0, -1.0, 5.0, 5.0), [dict(facing="up", z=0.0)], dict(vacuum=[VACUUM]))


class PocketSlice(unittest.TestCase):
    def test_the_fixture_has_a_node_exactly_on_the_slice(self):
        self.assertIn(0.0 - window.POCKET_SLICE_UM, X[:, 2].tolist())
        self.assertAlmostEqual(sum(abs(np.linalg.det(X[t[1:]] - X[t[0]])) / 6.0 for t in TETS), 32.0, delta=1e-12)

    def test_the_footprint_equals_the_exact_section(self):
        depth, polys = pocket()[0.0]
        self.assertEqual(depth, 2.0)
        self.assertEqual(len(polys), 1)
        self.assertEqual(list(polys[0].interiors), [])
        self.assertAlmostEqual(polys[0].area, 16.0, delta=1e-9)
        self.assertAlmostEqual(polys[0].symmetric_difference(box(0.0, 0.0, 4.0, 4.0)).area, 0.0, delta=1e-9)

    def test_the_slice_on_the_node_still_shows_the_fault(self):   # the move taken away: a part of the section missing
        with mock.patch.object(window, "off_node_levels", side_effect=lambda lv, zs, deeper: zs):
            depth, polys = pocket()[0.0]
        self.assertLess(sum(p.area for p in polys), 16.0 - 1e-3)
        self.assertGreater(box(0.0, 0.0, 4.0, 4.0).difference(polys[0]).area, 1e-3)

    def test_the_move_is_the_die_slice_rule(self):
        lv = np.array([-2.0, -1.5, -1.0, -0.06, 0.0])
        self.assertEqual(window.off_node_levels(lv, -0.06, -1), 0.5 * (-0.06 + -1.0))   # to the next level deeper
        self.assertEqual(window.off_node_levels(lv, -0.06 + 2e-6, -1), -0.06 + 2e-6)     # beyond SNAP_UM: kept
        self.assertEqual(window.off_node_levels(lv, -2.0, -1), 0.5 * (-2.0 + -1.5))      # the last level: the shallower
        self.assertEqual(window.off_node_levels(lv, 0.0, 1), 0.5 * (0.0 + -0.06))
        with mock.patch.object(window, "off_node_levels", wraps=window.off_node_levels) as spy:
            pocket()
            window.die_slice(X[TETS], -1.0, box(-1.0, -1.0, 5.0, 5.0), -1)
        self.assertEqual(spy.call_count, 2)   # one helper of both slices


if __name__ == "__main__":
    unittest.main()
