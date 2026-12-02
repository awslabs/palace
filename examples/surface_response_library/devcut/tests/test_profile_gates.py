# Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
# SPDX-License-Identifier: Apache-2.0
"""THE PROFILE IN THE MATERIAL GATES (ruling P10BC-R26; the code review's MAJOR-4: a film of 0.06 or 0.15 um passed G1-G8):
G6 probes at 0.9 and 1.1 of the film and of the over-etch depth, so a thick mesh whose film or trench is not the profile's
fails; G2 / G3 read the sidewalls' and the trench walls' z-extent against the profile within 1e-6 um (a pocket's walls
left out). The material classes come from analytic stand-ins for the meshes' point locators."""
import json
import os
import sys
import unittest
from types import SimpleNamespace
from unittest import mock

import numpy as np
from shapely.geometry import Point, box

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__)))))
from devcut import gates  # noqa: E402

SQUARE = box(-2.5, -2.5, 2.5, 2.5)  # the metal of plane L1 (z = 0, facing up) in a 10-um box


class World:
    """the material at points: substrate (tag 1) below z = 0, vacuum (tag 2) above; with `film`, no element (metal) for
    0 < z < film on the square; with `oe`, vacuum for -oe < z < 0 off it (the trench)."""

    def __init__(self, m=None, film=None, oe=None):
        self.film, self.oe, self.tag = film, oe, np.array([1, 2])

    def find(self, pts):
        out = []
        for x, y, z in pts:
            on = SQUARE.contains(Point(x, y))
            if self.film is not None and 0 < z < self.film and on:
                out.append(-1)
            elif self.oe is not None and -self.oe < z < 0 and not on:
                out.append(1)
            else:
                out.append(0 if z < 0 else 1)
        return np.array(out)


class Dev(dict):
    """the thin device in DeviceIndex's form: one tetrahedron's box over the window (World classifies the points)."""
    vmin, vmax = -9.0 * np.ones((1, 3)), 9.0 * np.ones((1, 3))


def g6(film, oe):
    """G6 of a thick mesh with this film and trench against the thin device of the square."""
    dev = Dev(spec_json=json.dumps({"substrate": [1]}), X=np.zeros((4, 3)), tet=np.zeros((1, 4), int), tett=np.array([1]))
    pset = {"Planes": [{"Name": "L1", "Facing": "up", "SurfaceZ": 0.0,
                        "Polygons": [{"Outer": list(SQUARE.exterior.coords), "Holes": []}]}]}
    facts = {"box": [-5.0, -5.0, 5.0, 5.0], "z": [-3.0, 3.0]}
    with mock.patch.object(gates, "Locator", World):
        return gates.probes(None, facts, pset, dev, None, None, {"thick": World(film=film, oe=oe), "thin": World()})


class TestG6Profile(unittest.TestCase):
    def test_the_profile_passes(self):
        self.assertTrue(g6(gates.FILM, gates.OE)["pass"])

    def test_a_film_or_a_trench_off_the_profile_fails(self):  # the review's planted films 0.06 and 0.15 um
        for film, oe in ((0.06, gates.OE), (0.15, gates.OE), (gates.FILM, 0.03), (gates.FILM, 0.07)):
            r = g6(film, oe)
            self.assertFalse(r["pass"], (film, oe))
            self.assertGreater(r["mismatch"]["thick"], 0)
            self.assertEqual(r["mismatch"]["thin"], 0)


def walls(film, oe, rows=4, film_levels=None):
    """the vertical faces of a thick mesh (conforming: one node per point), each in `rows` element layers: the square's
    sidewall at x = 2.5 (tag 7, metal_air) from 0 to film (or at `film_levels`), the trench wall below it (tag 6,
    substrate_air) from -oe to 0, a pocket's wall at x = -4 (tag 6) from -20 to 0; and the metal's top (tag 7)."""
    nodes, tri, tags = {}, [], []

    def v(p):
        return nodes.setdefault(tuple(float(c) for c in p), len(nodes))

    side = np.linspace(0.0, film, rows + 1) if film_levels is None else np.asarray(film_levels, float)
    for x, zs, t in ((2.5, side, 7), (2.5, np.linspace(-oe, 0.0, rows + 1), 6), (-4.0, np.linspace(-20.0, 0.0, rows + 1), 6)):
        for a, b in zip(zs[:-1], zs[1:]):
            q = [v((x, -2.5, a)), v((x, 2.5, a)), v((x, 2.5, b)), v((x, -2.5, b))]
            tri += [[q[0], q[1], q[2]], [q[0], q[2], q[3]]]
            tags += [t, t]
    top = [v((-2.5, -2.5, side[-1])), v((2.5, -2.5, side[-1])), v((2.5, 2.5, side[-1])), v((-2.5, 2.5, side[-1]))]
    tri += [[top[0], top[1], top[2]], [top[0], top[2], top[3]]]
    tags += [7, 7]
    return SimpleNamespace(xyz=np.array(list(nodes), float), tri=np.array(tri), trit=np.array(tags))


POCKET = box(-9.0, -3.0, -4.0, 3.0).boundary
PLANE = {"Name": "L1", "SurfaceZ": 0.0, "Facing": "up"}
CAVITIES = [{"Plane": "L1", "Polygons": [{"Outer": list(box(-9.0, -3.0, -4.0, 3.0).exterior.coords), "Holes": []}]}]
TH = {"c1_air": 7, "substrate_air": 6}


class TestG2G3WallHeight(unittest.TestCase):
    def test_the_walls_of_the_profile_pass(self):
        m = walls(gates.FILM, gates.OE)
        self.assertEqual(gates.wall_z(m, [7], 0.0, gates.FILM), [0.0, gates.FILM])
        self.assertEqual(gates.wall_z(m, [6], -gates.OE, 0.0, POCKET), [-gates.OE, 0.0])
        self.assertTrue(gates.wall_height_ok(gates.wall_z(m, [7], 0.0, gates.FILM), 0.0, gates.FILM))
        self.assertTrue(gates.wall_height_ok(gates.wall_z(m, [6], -gates.OE, 0.0, POCKET), -gates.OE, 0.0))

    def test_a_pocket_wall_is_not_a_trench_wall(self):
        # without the outline the pocket's wall (-20 to 0 um) is read as a trench wall
        self.assertEqual(gates.wall_z(walls(gates.FILM, gates.OE), [6], -gates.OE, 0.0), [-20.0, 0.0])

    def test_a_film_or_a_trench_off_the_profile_fails(self):
        for film, oe in ((0.06, gates.OE), (0.15, gates.OE), (gates.FILM + 2e-6, gates.OE)):
            self.assertFalse(gates.wall_height_ok(gates.wall_z(walls(film, oe), [7], 0.0, gates.FILM), 0.0, gates.FILM))
        for oe in (0.03, 0.07, gates.OE - 2e-6):
            w = gates.wall_z(walls(gates.FILM, oe), [6], -gates.OE, 0.0, POCKET)
            self.assertFalse(gates.wall_height_ok(w, -gates.OE, 0.0), oe)
        self.assertFalse(gates.wall_height_ok(None, 0.0, gates.FILM))

    def test_g2_g3_fail_on_the_wall_height_alone(self):  # the planted films keep >= 2 layers: only the height fails
        g2, g3 = gates.film_and_trench(walls(gates.FILM, gates.OE), TH, PLANE, CAVITIES, True)
        self.assertEqual((g2["pass"], g3["pass"], round(g2["n_film"], 9), g3["wall_z"]), (True, True, 4.0, [-gates.OE, 0.0]))
        for film, oe, which in ((0.06, gates.OE, 0), (0.15, gates.OE, 0), (gates.FILM, 0.03, 1), (gates.FILM, 0.07, 1)):
            g = gates.film_and_trench(walls(film, oe, rows=8), TH, PLANE, CAVITIES, True)
            self.assertGreaterEqual(g[which]["n_film" if which == 0 else "n_overetch"], 2.0)
            self.assertEqual((g[which]["pass"], g[1 - which]["pass"]), (False, True), (film, oe))
        # a 0.15-um film meshed with a node row at the profile's 0.1 um: its wall goes on past the film
        g2, g3 = gates.film_and_trench(walls(0.15, gates.OE, film_levels=[0.0, 0.05, 0.1, 0.15]), TH, PLANE, CAVITIES, True)
        self.assertEqual((g2["wall_z"], round(g2["n_film"], 9), g2["pass"], g3["pass"]), ([0.0, 0.15], 2.0, False, True))


if __name__ == "__main__":
    unittest.main()
