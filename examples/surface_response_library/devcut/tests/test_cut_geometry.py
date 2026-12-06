# Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
# SPDX-License-Identifier: Apache-2.0
"""A CUT THAT RAISES ENDS NOT-BUILT BY A NAMED CAUSE (P10BC-R118 (4), owed from session c8): an exception of the geometry
library (shapely / GEOS) inside the window or corner cut (devcut.window.main) is the build's NOT-BUILT number with the cause
CUT-GEOMETRY and the exception's first line in its chain, nothing meshed, and never a repair of the metal. The plant: the
synthetic corner (tests/synth.py) cut for real, its first metal union replaced by a bow-tie (a self-intersecting ring), so
that the window's own overlay with its box raises inside GEOS."""
import json
import os
import sys
import tempfile
import unittest
from unittest import mock

import shapely
from shapely.geometry import Polygon

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__)))))
from devcut import build, cut, localdev, window  # noqa: E402
from devcut.tests import synth  # noqa: E402

BOW_TIE = Polygon([(0.0, 0.0), (1.0, 1.0), (1.0, 0.0), (0.0, 1.0)])  # invalid: its ring crosses itself at (0.5, 0.5)
# P10BC-R121 MINOR-3: invalid, yet the window's overlays raise on neither (GEOS 3.14.1): a ring touching itself at (1, 1)
SELF_TOUCHING = Polygon([(0.0, 0.0), (2.0, 0.0), (1.0, 1.0), (2.0, 2.0), (0.0, 2.0), (1.0, 1.0)])


def build_planted(d, **plants):
    """the synthetic corner cut for real and built with window.<name> replaced by each plant (a mock's side_effect)"""
    cut.cut_problem(localdev.Device(synth.device()), synth.problem(), d, "m11")
    with mock.patch.object(build.mesh, "Worker"), mock.patch.object(window.shapely, "make_valid", side_effect=AssertionError):
        with mock.patch.multiple(window, **{k: mock.DEFAULT for k in plants}) as m:
            for k, f in plants.items():
                m[k].side_effect = f
            return build.build_model(d, float(synth.problem()["R"]), "PLAIN", [0.1, 0.05, 90.0, 0.0, 0.0]), m


class TestCutGeometry(unittest.TestCase):
    def test_the_plant_is_invalid_and_the_library_raises_on_it(self):
        self.assertFalse(BOW_TIE.is_valid)
        with self.assertRaises(shapely.errors.GEOSException):
            BOW_TIE.intersection(shapely.box(0.0, 0.0, 0.5, 1.0))

    def test_a_planted_invalid_metal_polygon_is_not_built_by_cut_geometry(self):
        with tempfile.TemporaryDirectory() as d:
            cut.cut_problem(localdev.Device(synth.device()), synth.problem(), d, "m11")
            patches = (mock.patch.object(build.mesh, "Worker"),
                       mock.patch.object(window, "union_tris", return_value=BOW_TIE),
                       mock.patch.object(window.shapely, "make_valid", side_effect=AssertionError("a repair")))
            with patches[0] as worker, patches[1] as planted, patches[2] as repair:
                rec = build.build_model(d, float(synth.problem()["R"]), "PLAIN", [0.1, 0.05, 90.0, 0.0, 0.0])
            self.assertTrue(planted.called)
            repair.assert_not_called()
            self.assertFalse(rec["built"])
            n = rec["number"]
            self.assertEqual((rec["cause"], n["reason"], n["word"], n["cause"]),
                             ("CUT-GEOMETRY", "NOT-BUILT", "CUT-GEOMETRY", "CUT-GEOMETRY"))
            self.assertRegex(n["cause_chain"], r"^CUT-GEOMETRY: GEOSException: TopologyException: [^\n]+$")
            self.assertNotIn("error", rec)   # no traceback: the named cause alone
            self.assertEqual((rec["meshes"], rec["levels"]), ({}, []))
            worker.return_value.stop.assert_called_once()
            with open(os.path.join(d, "build.json")) as f:
                self.assertEqual(json.load(f)["number"]["cause_chain"], n["cause_chain"])

    def test_an_invalid_metal_polygon_that_raises_nowhere_is_not_built_before_anything_is_written(self):  # MINOR-3
        self.assertEqual(shapely.is_valid_reason(SELF_TOUCHING), "Ring Self-intersection[1 1]")
        with tempfile.TemporaryDirectory() as d:
            rec, m = build_planted(d, clean_slivers=lambda u, B: (SELF_TOUCHING, {"slits": 0, "slivers": 0}))
            self.assertTrue(m["clean_slivers"].called)
            self.assertEqual((rec["built"], rec["cause"], rec["number"]["reason"]), (False, "CUT-GEOMETRY", "NOT-BUILT"))
            self.assertRegex(rec["number"]["cause_chain"],
                             r"^CUT-GEOMETRY: InvalidCutPolygon: plane L\d polygon \d+: Ring Self-intersection\[1 1\]$")
            self.assertEqual([f for _, _, fs in os.walk(d) for f in fs if f.startswith("pset-")], [])   # nothing written

    def test_an_invalid_cavity_is_not_built_before_anything_is_written(self):   # MINOR-3: a pocket's footprint
        with tempfile.TemporaryDirectory() as d:
            rec, m = build_planted(d, pockets=lambda dev, X, B, planes, spec: {planes[0]["z"]: (20.0, [BOW_TIE])})
            self.assertTrue(m["pockets"].called)
            self.assertEqual((rec["built"], rec["cause"]), (False, "CUT-GEOMETRY"))
            self.assertRegex(rec["number"]["cause_chain"],
                             r"^CUT-GEOMETRY: InvalidCutPolygon: cavity of plane L\d polygon 0: Self-intersection\[0\.5 0\.5\]$")
            self.assertEqual([f for _, _, fs in os.walk(d) for f in fs if f.startswith("pset-")], [])

    def test_an_invalid_die_footprint_is_not_built_before_anything_is_written(self):   # P10BC-R139 F1 (B13's set)
        ring = [list(v) for v in SELF_TOUCHING.exterior.coords[:-1]]
        die = lambda dev, X, B, out, spec, mu: [{"Plane": out[0]["Name"], "Polygons": [{"Outer": ring, "Holes": []}]}]  # noqa
        with tempfile.TemporaryDirectory() as d:
            rec, m = build_planted(d, die_footprints=die)
            self.assertTrue(m["die_footprints"].called)
            self.assertEqual((rec["built"], rec["cause"], rec["number"]["reason"]), (False, "CUT-GEOMETRY", "NOT-BUILT"))
            self.assertRegex(rec["number"]["cause_chain"], r"^CUT-GEOMETRY: InvalidCutPolygon: die footprint of plane "
                             r"L\d polygon 0: Ring Self-intersection\[1 1\]$")
            self.assertEqual([f for _, _, fs in os.walk(d) for f in fs if f.startswith("pset-")], [])

    def test_an_invalid_bump_footprint_is_not_built_before_anything_is_written(self):   # P10BC-R139 F1 (the bumps)
        real = window.finish

        def bump(*a):   # finish with one bump footprint the bow tie (the synthetic device has no bump triangles)
            a[9]["Bumps"] = [{"Conductor": "ground", "Footprint": [list(v) for v in BOW_TIE.exterior.coords[:-1]]}]
            return real(*a)
        with tempfile.TemporaryDirectory() as d:
            rec, m = build_planted(d, finish=bump)
            self.assertTrue(m["finish"].called)
            self.assertEqual((rec["built"], rec["cause"], rec["number"]["reason"]), (False, "CUT-GEOMETRY", "NOT-BUILT"))
            self.assertRegex(rec["number"]["cause_chain"],
                             r"^CUT-GEOMETRY: InvalidCutPolygon: bump 0 polygon 0: Self-intersection\[0\.5 0\.5\]$")
            self.assertEqual([f for _, _, fs in os.walk(d) for f in fs if f.startswith("pset-")], [])

    def test_a_ring_the_library_cannot_make_is_named_too(self):
        p = {"Planes": [{"Name": "L1", "Polygons": [{"Conductor": "ground", "Outer": [[0.0, 0.0], [1.0, 0.0]], "Holes": []}]}]}
        with self.assertRaisesRegex(window.CutGeometryError, r"^CUT-GEOMETRY: InvalidCutPolygon: plane L1 polygon 0: "):
            window.check_valid(p)
        window.check_valid({"Planes": [{"Name": "L1", "Polygons": [{"Outer": [[0, 0], [1, 0], [0, 1]], "Holes": []}]}]})

    def test_a_named_refusal_of_the_window_is_not_taken_for_cut_geometry(self):
        with mock.patch.object(window, "main", side_effect=window.UnionError("UNION: METAL: 1 um2 of 2")):
            with self.assertRaises(window.UnionError):
                build.window_at(None, "m", "/nonexistent-window-dir", 1.9, 6.0)


if __name__ == "__main__":
    unittest.main()
