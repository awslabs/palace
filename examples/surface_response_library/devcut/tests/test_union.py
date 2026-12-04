# Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
# SPDX-License-Identifier: Apache-2.0
"""BUILDER RULE B14 (P10b-3 fix (vi), ruling P10BC-R28): every union of tiling pieces holds them all. The fixture is
the 73 cross-sections of DESIGN-C model m799's pocket slice (devcut.window.pockets), whose plain union under
shapely 2.2.0 / GEOS 3.14.1 drops one piece of 5.10 um2."""
import json
import os
import sys
import tempfile
import unittest
from unittest import mock

import shapely
from shapely.geometry import Polygon, box

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__)))))
from devcut import build, window  # noqa: E402

FIXTURE = os.path.join(os.path.dirname(os.path.abspath(__file__)), "data", "union_m799_pocket.json")


def m799_pieces():
    with open(FIXTURE) as f:
        s = json.load(f)["slices"][0]
    return [Polygon(c) for c in s["pieces"]], s["sum_um2"]


class TilingUnion(unittest.TestCase):
    def test_the_m799_slice_union_holds_every_piece(self):
        pieces, total = m799_pieces()
        self.assertEqual(len(pieces), 73)
        u = window.tiling_union(pieces, "m799")
        self.assertLessEqual(abs(u.area - total), window.UNION_REL_TOL * total)
        lost = sum(p.difference(u).area for p in pieces)
        self.assertLessEqual(lost, window.UNION_REL_TOL * total)  # the 5.10-um2 piece is in the union
        self.assertEqual(len(window.polys_of(u)), 1)

    def test_the_fixture_still_shows_the_library_fault(self):
        pieces, total = m799_pieces()
        loss = total - shapely.union_all(pieces).area
        if loss <= window.UNION_REL_TOL * total:
            self.skipTest("this shapely / GEOS unites the fixture plainly (%.3g um2 off): only B14's pass path is read" % loss)
        self.assertAlmostEqual(loss, 5.10372, places=4)

    def test_a_sound_union_is_the_plain_union_unchanged(self):
        pieces = [Polygon([(0, 0), (2, 0), (2, 1)]), Polygon([(0, 0), (2, 1), (0, 1)]), Polygon([(2, 0), (3, 0), (3, 1), (2, 1)])]
        self.assertEqual(window.tiling_union(pieces, "sound").wkb, shapely.union_all(pieces).wkb)

    def test_pieces_that_overlap_are_a_sound_union_unchanged(self):
        pieces = [box(0, 0, 1, 1), box(0.5, 0, 1.5, 1)]  # the turned-frame control's T-junction overlap, writ large
        self.assertEqual(window.tiling_union(pieces, "overlap").wkb, shapely.union_all(pieces).wkb)

    def test_a_union_that_drops_a_piece_plainly_and_on_the_grid_is_refused(self):
        real = shapely.union_all
        with mock.patch.object(window.shapely, "union_all", side_effect=lambda p, **kw: real(p[1:], **kw)):
            with self.assertRaisesRegex(window.UnionError, "UNION: dropped: "):
                window.tiling_union([box(0, 0, 1, 1), box(1, 0, 2, 1)], "dropped")

    def test_a_union_that_adds_area_is_refused(self):
        real = shapely.union_all
        with mock.patch.object(window.shapely, "union_all", side_effect=lambda p, **kw: real(list(p) + [box(5, 5, 6, 6)], **kw)):
            with self.assertRaisesRegex(window.UnionError, "UNION: widened: "):
                window.tiling_union([box(0, 0, 1, 1), box(0.5, 0, 1.5, 1)], "widened")

    def test_a_union_refusal_is_a_not_built_number_and_nothing_is_meshed(self):
        refused = window.UnionError("UNION: POCKET slice z 0: 1 um2 of its pieces' 2")
        patches = (mock.patch.object(build.gates, "DeviceIndex"), mock.patch.object(build.mesh, "Worker"),
                   mock.patch.object(build.window, "main", side_effect=refused))
        with tempfile.TemporaryDirectory() as d, patches[0], patches[1] as worker, patches[2]:
            rec = build.build_model(d, 1.9, "PLAIN", [0.1, 0.05, 90.0, 0.0, 0.0])
            self.assertFalse(rec["built"])
            self.assertEqual((rec["cause"], rec["number"]["reason"], rec["number"]["word"]), ("UNION", "NOT-BUILT", "UNION"))
            self.assertEqual((rec["meshes"], rec["levels"]), ({}, []))
            worker.return_value.stop.assert_called_once()
            with open(os.path.join(d, "build.json")) as f:
                self.assertEqual(json.load(f)["cause"], "UNION")


if __name__ == "__main__":
    unittest.main()
