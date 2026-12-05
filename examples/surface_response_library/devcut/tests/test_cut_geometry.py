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

    def test_a_named_refusal_of_the_window_is_not_taken_for_cut_geometry(self):
        with mock.patch.object(window, "main", side_effect=window.UnionError("UNION: METAL: 1 um2 of 2")):
            with self.assertRaises(window.UnionError):
                build.window_at(None, "m", "/nonexistent-window-dir", 1.9, 6.0)


if __name__ == "__main__":
    unittest.main()
