# Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
# SPDX-License-Identifier: Apache-2.0
"""BUILDER RULE B13 (P10b-3 fix (i)): the die footprint of each plane inside the box, from the device's substrate
tetrahedra. Invented devices: a substrate slab of Kuhn tetrahedra under an up-facing plane (z 0) or above a down-facing
one (z 4.8), box 10 x 10 um, kept substrate 19 um (the far slice 18.5 um in)."""
import itertools
import os
import sys
import unittest

import numpy as np
from shapely.geometry import Point, Polygon, box as sbox

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__)))))
from devcut import join, split_planes, window  # noqa: E402

B = sbox(0.0, 0.0, 10.0, 10.0)
SPEC = {"substrate": [1], "vacuum": [2]}
UP = {"Name": "L1", "SurfaceZ": 0.0, "Facing": "up", "SubstrateThickness": 19.0}
DOWN = {"Name": "L2", "SurfaceZ": 4.8, "Facing": "down", "SubstrateThickness": 19.0}


def slab(x1, z0, z1, top_dx=0.0, x0=0.0, tag=1):
    """one hexahedron [x0, x1] x [0, 10] x [z0, z1] of material tag (1 substrate, 2 vacuum) in 6 tetrahedra; top_dx moves
    its x1 side's z1 edge."""
    P = lambda i, j, k: [(x1 + top_dx * k) if i else x0, 10.0 if j else 0.0, z1 if k else z0]
    tets = []
    for perm in itertools.permutations(range(3)):
        v, path = [0, 0, 0], [(0, 0, 0)]
        for a in perm:
            v[a] = 1
            path.append(tuple(v))
        tets.append([P(*q) for q in path])
    X = np.array(tets, dtype=float).reshape(-1, 3)
    return {"X": X, "tet": np.arange(len(X)).reshape(-1, 4), "tett": np.full(len(tets), tag)}


def stack(*parts):
    X = np.concatenate([d["X"] for d in parts])
    return {"X": X, "tet": np.arange(len(X)).reshape(-1, 4), "tett": np.concatenate([d["tett"] for d in parts])}


def edge(x1, z0, z1, **kw):
    """the die [0, x1] and the device's vacuum beside it, [x1, 10] (the exterior around a top die)."""
    return stack(slab(x1, z0, z1, **kw), slab(10.0, z0, z1, x0=x1, tag=2))


def hexa(corner, z0, z1, tag):
    """slab's 6 tetrahedra on the plan quadrilateral corner(i, j) (i, j in 0 / 1; vertical sides) x [z0, z1]."""
    tets = []
    for perm in itertools.permutations(range(3)):
        v, path = [0, 0, 0], [(0, 0, 0)]
        for a in perm:
            v[a] = 1
            path.append(tuple(v))
        tets.append([[*corner(i, j), z1 if k else z0] for i, j, k in path])
    X = np.array(tets, dtype=float).reshape(-1, 3)
    return {"X": X, "tet": np.arange(len(X)).reshape(-1, 4), "tett": np.full(len(tets), tag)}


TURN = np.tan(np.radians(7.0))


def rx(y, t=TURN):
    """the die edge x = 5 + (y - 5) t (turned by atan t), its points F1-rounded."""
    return round(5.0 + (y - 5.0) * t, 6)


def turned_edge(ys, z0, z1, t=TURN):
    """the die left of the turned edge, its side read at the levels ys, and the device's vacuum right of it."""
    q = list(zip(ys, ys[1:]))
    parts = [hexa(lambda i, j, a=a, b=b: ((rx((a, b)[j], t) if i else 0.0), (a, b)[j]), z0, z1, 1) for a, b in q]
    parts += [hexa(lambda i, j, a=a, b=b: ((10.0 if i else rx((a, b)[j], t)), (a, b)[j]), z0, z1, 2) for a, b in q]
    return stack(*parts)


def run(dev, plane, metal=None):
    return window.die_footprints(dev, dev["X"], B, [plane], SPEC, [metal if metal is not None else Polygon()])


class DieFootprint(unittest.TestCase):
    def test_a_die_over_the_whole_box_writes_nothing(self):
        self.assertEqual(run(slab(10.0, -20.0, 0.0), UP), [])
        self.assertEqual(run(slab(10.0, 4.8, 24.8), DOWN), [])

    def test_a_die_edge_inside_the_box_is_its_footprint_on_either_facing(self):
        for plane, z0, z1 in ((UP, -20.0, 0.0), (DOWN, 4.8, 24.8)):
            (e,) = run(edge(6.0, z0, z1), plane)
            self.assertEqual((e["Plane"], len(e["Polygons"])), (plane["Name"], 1))
            self.assertAlmostEqual(Polygon(e["Polygons"][0]["Outer"]).area, 60.0, places=9)
            s = e["Source"]
            self.assertEqual((s["rule"], s["die_um2"], s["slope_um"], s["far_depth_um"]), ("B13", 60.0, 0.0, 18.5))
            self.assertAlmostEqual(s["edge_um"], 10.0, delta=1e-5)  # the outline off the box wall (less SNAP_UM at its ends)

    def test_the_refusals_by_name(self):
        cases = (("DIE-SLOPE", edge(6.0, -20.0, 0.0, top_dx=0.5), UP, None),
                 ("DIE-SLOPE", stack(edge(6.0, -20.0, -10.0), edge(8.0, -10.0, 0.0)), UP, None),  # an overhang
                 ("DIE-METAL", edge(6.0, -20.0, 0.0), UP, sbox(5.0, 0.0, 8.0, 10.0)),
                 ("DIE-THIN", edge(6.0, -1.0, 0.0), dict(UP, SubstrateThickness=1.0), None),
                 ("DIE-ABSENT", slab(10.0, 4.8, 24.8, tag=2), DOWN, None))  # vacuum, no die, over the down-facing plane
        for word, dev, plane, metal in cases:
            with self.assertRaisesRegex(window.DieError, "^%s: plane " % word):
                run(dev, plane, metal)
        self.assertEqual(len(run(edge(6.0, -20.0, 0.0), UP, sbox(1.0, 0.0, 5.0, 10.0))), 1)  # metal on the die

    def test_a_pocket_inside_the_die_is_no_die_edge(self):
        self.assertEqual(run(stack(slab(10.0, -20.0, -10.0), edge(6.0, -10.0, 0.0)), UP), [])

    def test_a_device_that_ends_inside_the_box_is_not_a_die_edge(self):  # the route lane's window cuts' form
        self.assertEqual(run(slab(6.0, -20.0, 0.0), UP), [])

    def test_a_slice_on_a_node_level_moves_and_reads_the_whole_die(self):
        (e,) = run(stack(edge(6.0, -20.0, -18.5), edge(6.0, -18.5, 0.0)), UP)
        self.assertAlmostEqual(Polygon(e["Polygons"][0]["Outer"]).area, 60.0, places=9)
        self.assertAlmostEqual(e["Source"]["moved_um"], -0.75, places=6)  # to the midpoint of the next layer deeper (-20 .. -18.5)

    def test_a_film_that_runs_to_the_die_edge_is_written_on_the_metal_outline(self):  # P10b-3 fix (i-b)
        ys = (0.0, 3.3, 6.7, 10.0)
        metal = Polygon([(0.0, 0.0)] + [(rx(y), y) for y in (0.0, 2.1, 5.4, 8.8, 10.0)] + [(0.0, 10.0)])
        read = Polygon([(0.0, 0.0)] + [(rx(y), y) for y in ys] + [(0.0, 10.0)])
        self.assertGreater(metal.difference(read).area, 1e-9)  # the two readings of one edge leave slivers
        (e,) = run(turned_edge(ys, -20.0, 0.0), UP, metal)
        F = Polygon(e["Polygons"][0]["Outer"])
        self.assertLess(metal.difference(F).area, 1e-12)
        self.assertEqual([d for d in (F.exterior.distance(Point(v)) for v in metal.exterior.coords) if 0.0 < d < 1e-4], [])

    def test_any_turn_and_any_two_readings_of_one_edge(self):  # (i-b)'s seeded test, declared in FIX-NOTE s.5d
        rng = np.random.default_rng(20261202)
        levels = lambda: (0.0, *np.round(np.sort(rng.uniform(0.5, 9.5, rng.integers(3, 9))), 6), 10.0)  # noqa: E731
        for _ in range(40):
            t = np.tan(np.radians(rng.uniform(1.0, 40.0)))
            ys, ym = levels(), levels()
            metal = Polygon([(0.0, 0.0)] + [(rx(y, t), y) for y in ym] + [(0.0, 10.0)])
            (e,) = run(turned_edge(ys, -20.0, 0.0, t), UP, metal)
            F = Polygon(e["Polygons"][0]["Outer"])
            self.assertLess(metal.difference(F).area, 1e-12)
            self.assertEqual([d for d in (F.exterior.distance(Point(v)) for v in metal.exterior.coords) if 0.0 < d < 1e-4], [])

    def test_a_die_edge_off_the_metal_is_not_moved(self):  # P10b-3 fix (i-b): within DIE_SNAP_UM only
        plain = Polygon(run(edge(6.0, -20.0, 0.0), UP)[0]["Polygons"][0]["Outer"])
        (e,) = run(edge(6.0, -20.0, 0.0), UP, sbox(1.0, 0.0, 5.5, 10.0))  # the metal's vertices on the box wall join it
        F = e["Polygons"][0]["Outer"]
        self.assertEqual((Polygon(F).symmetric_difference(plain).area, [6.0, 0.0] in F, [6.0, 10.0] in F), (0.0, True, True))

    def test_the_split_sets_keep_their_own_plane_and_the_join_names_the_die_wall(self):
        pl = lambda n, z, f: {"Name": n, "SurfaceZ": z, "Facing": f, "SubstrateThickness": 19.0,
                              "Polygons": [{"Conductor": "ground", "Outer": [[1, 1], [2, 1], [2, 2]], "Holes": []}]}
        die = {"Plane": "L2", "Polygons": [{"Outer": [[0, 0], [6, 0], [6, 10], [0, 10]], "Holes": []}], "Source": {}}
        pset = {"Name": "w0", "Box": {"X": [0, 10], "Y": [0, 10]}, "Planes": [pl("L1", 0.0, "up"), pl("L2", 4.8, "down")],
                "DieFootprint": [die]}
        sets = dict(split_planes.plane_sets(pset))
        self.assertNotIn("DieFootprint", sets["L1"])
        self.assertEqual(sets["L2"]["DieFootprint"], [die])
        self.assertEqual(join.window_table(pset)["die_wall_L2"], (2, 11462))
        self.assertNotIn("die_wall_L2", join.window_table(dict(pset, DieFootprint=[])))


if __name__ == "__main__":
    unittest.main()
