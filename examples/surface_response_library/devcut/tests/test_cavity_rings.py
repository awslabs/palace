# Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
# SPDX-License-Identifier: Apache-2.0
"""A CAVITY'S RINGS ARE CANONICAL (devcut.window.canonical_polygons, P10BC-R121 MINOR-1): the same pocket geometry gives the
same bytes whatever vertex its rings start at and whatever order its polygons come in, as the plane polygons do (bld-cut
rule F1). Before, a cavity's ring kept the vertex the geometry library started it at (1 of 120 list members of the B1
review's battery: equal geometry, other bytes)."""
import copy
import json
import os
import sys
import unittest

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__)))))
from devcut import window  # noqa: E402

SQUARE = [[0.0, 0.0], [4.0, 0.0], [4.0, 4.0], [0.0, 4.0]]       # counter-clockwise, from its smallest vertex
HOLE = [[1.0, 1.0], [1.0, 2.0], [2.0, 2.0], [2.0, 1.0]]         # clockwise
TRIANGLE = [[6.0, 0.0], [8.0, 0.0], [7.0, 1.0]]


def rotated(r, k):
    return r[k:] + r[:k]


def pset(cavity_polygons):
    return {"Planes": [{"Name": "L1", "Polygons": [{"Conductor": "ground", "Outer": rotated(SQUARE, 2), "Holes": []}]}],
            "Cavities": [{"Plane": "L1", "Depth": 20.0, "Polygons": cavity_polygons}]}


def written(p):
    p = copy.deepcopy(p)
    window.canonical_polygons(p)
    return json.dumps(p, indent=1)


class CanonicalCavityRings(unittest.TestCase):
    def test_a_rotated_cavity_ring_gives_the_same_bytes(self):
        ref = written(pset([{"Outer": SQUARE, "Holes": [HOLE]}]))
        for k in range(1, 4):
            for j in range(4):
                self.assertEqual(written(pset([{"Outer": rotated(SQUARE, k), "Holes": [rotated(HOLE, j)]}])), ref)

    def test_the_canonical_cavity_starts_at_its_smallest_vertex_and_keeps_its_sense(self):
        p = pset([{"Outer": rotated(SQUARE, 3), "Holes": [rotated(HOLE, 1)]}])
        window.canonical_polygons(p)
        q = p["Cavities"][0]["Polygons"][0]
        self.assertEqual((q["Outer"], q["Holes"]), (SQUARE, [HOLE]))

    def test_the_cavity_polygons_and_holes_are_sorted(self):
        a = {"Outer": rotated(SQUARE, 1), "Holes": [rotated(HOLE, 2), [[2.5, 2.5], [2.5, 3.0], [3.0, 3.0]]]}
        b = {"Outer": rotated(TRIANGLE, 2), "Holes": []}
        one, two = written(pset([a, b])), written(pset([b, a]))
        self.assertEqual(one, two)
        cav = json.loads(one)["Cavities"][0]["Polygons"]
        self.assertEqual([q["Outer"][0] for q in cav], [[0.0, 0.0], [6.0, 0.0]])
        self.assertEqual([h[0] for h in cav[0]["Holes"]], [[1.0, 1.0], [2.5, 2.5]])

    def test_two_polygons_touching_at_their_common_smallest_vertex_give_one_byte_form(self):   # P10BC-R139 F2
        up, down = [[0.0, 0.0], [2.0, 1.0], [1.0, 2.0]], [[0.0, 0.0], [1.0, -2.0], [2.0, -1.0]]   # equal vertex counts
        a, b = {"Outer": rotated(up, 1), "Holes": []}, {"Outer": rotated(down, 2), "Holes": []}
        self.assertEqual(written(pset([a, b])), written(pset([b, a])))
        p = [dict(q, Conductor="ground") for q in (a, b)]   # the plane polygons (by conductor, then the whole ring)
        self.assertEqual(written({"Planes": [{"Name": "L1", "Polygons": copy.deepcopy(p)}]}),
                         written({"Planes": [{"Name": "L1", "Polygons": copy.deepcopy(p[::-1])}]}))
        self.assertEqual(json.loads(written(pset([b, a])))["Cavities"][0]["Polygons"][0]["Outer"], down)
        bumps = [{"Conductor": "ground", "Footprint": r} for r in (rotated(up, 2), rotated(down, 1))]
        self.assertEqual(written({"Planes": [], "Bumps": bumps}), written({"Planes": [], "Bumps": bumps[::-1]}))
        big = [[0.0, 0.0], [10.0, 0.0], [10.0, 10.0], [0.0, 10.0]]   # two holes touching at their common (2, 2)
        h1, h2 = [[2.0, 2.0], [4.0, 6.0], [6.0, 4.0]], [[2.0, 2.0], [7.0, 3.0], [7.0, 1.0]]
        self.assertEqual(written(pset([{"Outer": big, "Holes": [rotated(h1, 1), h2]}])),
                         written(pset([{"Outer": big, "Holes": [h2, rotated(h1, 2)]}])))

    def test_a_polygon_set_without_cavities_is_as_before(self):
        p = pset([])
        del p["Cavities"]
        window.canonical_polygons(p)
        self.assertNotIn("Cavities", p)
        self.assertEqual(p["Planes"][0]["Polygons"][0]["Outer"], SQUARE)


if __name__ == "__main__":
    unittest.main()
