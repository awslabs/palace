# Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
# SPDX-License-Identifier: Apache-2.0
"""devcut.cellref (ERRATA-v2 E2; page 7e's F8 (5) CELL, SCH-R54 (4), SCH-R55; CONTRACT-B2 4): the computed reference VR, MR
against closed forms, each within the page's lattice bar (b_V / 10 relative, 0.02 um): a straight tube with its film between
collinear neighbours of another slot (the claim's ends: flat cuts), a 90-degree turn with free ends, the 2D half-disk, the 2D
strip of width 1.2 R whose cell stops at the bisector (a full disk would be D-REFUSED CELL)."""
import math
import os
import tempfile
import unittest

import numpy as np
from shapely.geometry import Polygon

from devcut import cellread, cellref, configure

R, T, L = 1.9, 0.1, 6.03          # L: the far end off the lattice planes (a coherent error would show there)
BAR_V, BAR_M = cellread.B_V / 10.0, 0.02          # SCH-R54 (4): the lattice's error at most a tenth of each bar


def film_disc():
    """the film's part of the disc of radius R about the edge (metal on y < 0, z in [0, T]): area, its y and z moments."""
    s = math.sqrt(R * R - T * T)
    return (T * s + R * R * math.asin(T / R)) / 2.0, -(R * R * T - T ** 3 / 3.0) / 2.0, (R ** 3 - s ** 3) / 3.0


class Test3D(unittest.TestCase):
    def check(self, got, V, M):
        self.assertLessEqual(abs(got[0] / V - 1.0), BAR_V, (got[0], V))
        self.assertLessEqual(float(np.linalg.norm(got[1] - M)), BAR_M, (got[1], M))

    def test_a_straight_tube_with_its_film_between_collinear_neighbours(self):
        rows = [[[0, 0, 0], [L, 0, 0]], [[-5, 0, 0], [0, 0, 0]], [[L, 0, 0], [L + 5, 0, 0]]]
        metal = Polygon([(-10, -5), (L + 10, -5), (L + 10, 0), (-10, 0)])
        for owned, slots in ((0, [0, 1, 1]), (3, [3, 1, 2])):          # the owned slot first, then a higher slot
            c = cellref.Cell(rows, slots, owned, R, ([-10, -5, -5], [L + 10, 5, 5]), film=[(metal, 0.0, T)])
            got = cellref.reference(c, [-R, -R, -R], [L + R, R, R], [0.0, 0.0, 0.0])
            A, my, mz = film_disc()
            area = math.pi * R * R - A
            self.check(got, L * area, np.array([L / 2.0, -my / area, -mz / area]))

    def test_a_90_degree_turn_with_free_ends(self):
        rows = [[[4.0, 0, 0], [0, 0, 0]], [[0, 0, 0], [0, 4.0, 0]]]
        c = cellref.Cell(rows, [0, 0], 0, R, ([-10, -10, -10], [10, 10, 10]))
        got = cellref.reference(c, [-R, -R, -R], [4.0 + R, 4.0 + R, R], [0.0, 0.0, 0.0])
        th = math.pi / 2.0
        V = math.pi * R * R * 8.0 + 2.0 / 3.0 * R ** 3 * th - 4.0 / 3.0 * R ** 3 * math.tan(th / 2.0) + 4.0 / 3.0 * math.pi * R ** 3
        self.assertLessEqual(abs(got[0] / V - 1.0), BAR_V, (got[0], V))
        self.assertLessEqual(abs(got[1][0] - got[1][1]) + abs(got[1][2]), BAR_M)    # on the turn's mirror plane x = y, z = 0


class TestEntryHelpers(unittest.TestCase):
    def test_the_rows_of_the_legs_ownership_file_the_plane_sets_films_and_g_cell(self):
        with tempfile.TemporaryDirectory() as d:
            p = os.path.join(d, "ownership.csv")
            configure.write_ownership(p, [[[2.0, 3.0, 4.8, 2.0, 7.0, 4.8]]], [[2.0, 7.0, 4.8, 6.0, 7.0, 4.8]], R)
            rows, slots = cellref.ownership_rows(p)
        self.assertEqual(rows.tolist(), [[[2, 3, 4.8], [2, 7, 4.8]], [[2, 7, 4.8], [6, 7, 4.8]]])
        self.assertEqual(slots.tolist(), [0, 1])
        sq = [[0, 0], [1, 0], [1, 1], [0, 1]]
        pset = {"Process": {"MetalThickness": T}, "Planes": [
            {"SurfaceZ": 0.0, "Facing": "up", "Polygons": [{"Outer": sq, "Holes": []}]},
            {"SurfaceZ": 4.8, "Facing": "down", "Polygons": [{"Outer": sq, "Holes": []}]}]}
        self.assertEqual([(f[0].area, f[1], f[2]) for f in cellref.films_3d(pset)], [(1.0, 0.0, T), (1.0, 4.8 - T, 4.8)])
        lo, hi = [0.0, 0.0, 0.0], [10.0, 10.0, 10.0]
        self.assertTrue(cellref.gate_3d(rows, slots, [0], R, lo, hi))
        self.assertFalse(cellref.gate_3d(rows, slots, [0], R, [0.2, 0.0, 0.0], hi))          # 1.8 um from the box: G-CELL
        self.assertFalse(cellref.gate_3d(rows, slots, [0], R, lo, [10.0, 8.8, 10.0]))


class Test2D(unittest.TestCase):   # a section: its sites are points (rows (p, p)); um^2 = um^3 of the 1-um slice
    def test_the_half_disk(self):
        c = cellref.Cell([[[0.0, 0.0], [0.0, 0.0]]], [0], 0, R, ([-3 * R, -3 * R], [3 * R, 0.0]))
        V, M, _ = cellref.reference(c, [-R, -R], [R, R], [0.0, 0.0])
        self.assertLessEqual(abs(V / (math.pi * R * R / 2.0) - 1.0), BAR_V)
        self.assertLessEqual(float(np.linalg.norm(M - [0.0, -4.0 * R / (3.0 * math.pi)])), BAR_M)

    def test_a_strip_of_1_2_r_stops_the_cell_at_the_bisector_sch_r55(self):
        w, box = 1.2 * R, ([-3 * R, -3 * R], [3 * R, 3 * R])
        sites, film = [[[0.0, 0.0], [0.0, 0.0]], [[-w, 0.0], [-w, 0.0]]], [(None, [-w, 0.0], [0.0, T])]
        V, M, _ = cellref.reference(cellref.Cell(sites, [0, 1], 0, R, box, film), [-R, -R], [R, R], [0.0, 0.0])
        c = w / 2.0
        seg = R * R * math.acos(c / R) - c * math.sqrt(R * R - c * c)       # the disc beyond the bisector x = -c
        want = math.pi * R * R - seg - c * T
        self.assertLessEqual(abs(V / want - 1.0), BAR_V, (V, want))
        full, _, _ = cellref.reference(cellref.Cell(sites[:1], [0], 0, R, box, film), [-R, -R], [R, R], [0.0, 0.0])
        self.assertGreater(abs(full / V - 1.0), cellread.B_V)              # a full-disk cell would be D-REFUSED CELL
        self.assertGreater(M[0], 0.0)


if __name__ == "__main__":
    unittest.main()
