# Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
# SPDX-License-Identifier: Apache-2.0
"""THE PLANE SECTION OF A TETRAHEDRON (devcut.window.plane_crossings, P10BC-R114): an edge's crossing is read from the
edge's lower end, so an edge shared by two tetrahedra gives one point whatever their vertex orders. The fixture is a
SYNTHETIC conforming pair (one shared face, listed in other vertex orders; found by a seeded random search of 68,100 such
pairs, of which the crossing read from each tetrahedron's own first vertex sealed invalid in 101 and the lower-end read in
none): read per tetrahedron, its two sections met along a slit of round-off width and B6's mitre seal of their union
was an invalid ring that GEOS 3.14.1 refused in the overlay with the box (the TopologyException of a real window)."""
import os
import sys
import unittest
from unittest import mock

import numpy as np
import shapely
from shapely.geometry import box

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__)))))
from devcut import window  # noqa: E402

A = (-5.001102236229684, -5.464419128076614, 2.8584928737968243)
B = (1.5157003901677015, -1.3037663860936437, -1.3736118343066328)
C = (-7.94949008171672, -6.061339844870233, 0.6514782781663104)
D = (-5.526141546089361, -0.8908912065391891, 1.8250788611345257)
E = (-3.1548091504749984, -4.893548588911155, 0.7156539572187111)
X = np.array([A, B, C, D, E])
TETS = np.array([[0, 1, 2, 3], [1, 2, 4, 0]])   # the face (A, B, C) shared, listed in another order by the second
ZS = -0.06                                     # = the plane z 0 less POCKET_SLICE_UM, exactly
VACUUM = 7


def per_tetrahedron(v, zs):
    """the crossing as read before P10BC-R114: from each tetrahedron's own first vertex of the edge."""
    return [v[a, :2] + (zs - v[a, 2]) / (v[b, 2] - v[a, 2]) * (v[b, :2] - v[a, :2])
            for a, b in window.TET_EDGES if (v[a, 2] - zs) * (v[b, 2] - zs) < 0]


def shared(f):
    p, q = (f(X[t], ZS) for t in TETS)
    return {tuple(x) for x in p} & {tuple(y) for y in q}


def pocket():
    """B6's footprint of the pair; the pair alone is an overhang (its deepest vertex lies outside its surface section), which
    D1's POCKET-DEPTHS refuses: its floor reading (slice_area) is set aside here, the union is this file's subject."""
    dev = dict(tet=TETS, tett=np.array([VACUUM, VACUUM]))
    with mock.patch.object(window, "slice_area", return_value=1.0):
        return window.pockets(dev, X, box(-20.0, -20.0, 20.0, 20.0), [dict(facing="up", z=0.0)], dict(vacuum=[VACUUM]))


class PlaneCrossings(unittest.TestCase):
    def test_the_slice_is_the_one_pocket_slice(self):
        self.assertEqual(0.0 - window.POCKET_SLICE_UM, ZS)

    def test_the_shared_face_crosses_at_the_same_two_points_bit_for_bit(self):
        self.assertEqual(len(shared(window.plane_crossings)), 2)

    def test_the_fixture_still_shows_the_fault_read_per_tetrahedron(self):
        self.assertLess(len(shared(per_tetrahedron)), 2)
        with mock.patch.object(window, "plane_crossings", per_tetrahedron):
            with self.assertRaises(shapely.errors.GEOSException):
                pocket()

    def test_the_pocket_of_the_pair_is_one_valid_polygon_of_both_sections(self):
        pk = pocket()
        self.assertEqual(list(pk), [0.0])
        depth, polys = pk[0.0]
        self.assertEqual(depth, -X[:, 2].min())
        self.assertEqual(len(polys), 1)
        self.assertTrue(polys[0].is_valid)
        parts = [shapely.convex_hull(shapely.MultiPoint(window.plane_crossings(X[t], ZS))) for t in TETS]
        self.assertAlmostEqual(polys[0].area, sum(p.area for p in parts), delta=1e-9)

    def test_a_crossing_read_from_either_end_of_one_edge_is_the_same(self):
        v = X[TETS[0]]
        for a, b in window.TET_EDGES:
            if (v[a, 2] - ZS) * (v[b, 2] - ZS) < 0:
                w = v[[b, a]]
                self.assertTrue((window.plane_crossings(np.vstack([v[[a, b]], v[[a, b]]]), ZS)[0] ==
                                 window.plane_crossings(np.vstack([w, w]), ZS)[0]).all())

    def test_the_die_slice_of_the_pair_is_one_piece_by_the_same_crossings(self):
        with mock.patch.object(window, "plane_crossings", wraps=window.plane_crossings) as spy:
            fp, move = window.die_slice(X[TETS], ZS, box(-20.0, -20.0, 20.0, 20.0), -1)
        self.assertEqual(spy.call_count, 2)   # the one rule of both slices (B6's pocket, B13's die)
        self.assertEqual(move, 0.0)
        self.assertEqual(len(window.polys_of(fp)), 1)


if __name__ == "__main__":
    unittest.main()
