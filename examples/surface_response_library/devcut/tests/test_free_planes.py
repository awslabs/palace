# Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
# SPDX-License-Identifier: Apache-2.0
"""THE FREE-STANDING METAL PLANE (an air bridge's top): the device reader records a level of flat metal that no substrate
volume touches apart from the planes, at any count of triangles, and a device without one is read as before."""
import json
import os
import sys
import tempfile
import unittest

import numpy as np

sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", ".."))
from devcut import device  # noqa: E402
from devcut.tests import synth_bridge, synth_mesh  # noqa: E402


def planes_of(dev):
    free = json.loads(str(dev["free_planes_json"])) if "free_planes_json" in dev else None
    return json.loads(str(dev["planes_json"])), free


class FreePlanes(unittest.TestCase):
    def test_a_bridge_top_over_a_strip_is_a_free_standing_plane(self):
        """the bridge's top (two flat triangles at z = 10, vacuum on both sides) is a free plane, not a plane: the device is
        read (no exception), its one plane keeps its facing and substrate extent, and the bridge stays metal of the device."""
        m, cfg = synth_bridge.make(H=10.0)
        dev = device.read_device(m, cfg)
        planes, free = planes_of(dev)
        self.assertEqual(planes, [{"z": 0.0, "facing": "up", "substrate_thickness": 10.0}])
        self.assertEqual(free, [{"z": 10.0, "triangles": 2, "area_um2": 100.0}])
        self.assertIn(synth_bridge.ATTR["bridge"], dev["metal_attr"].tolist())

    def test_a_free_plane_is_recorded_at_any_count_of_triangles(self):
        """the count rule of the planes (fewer than ten flat triangles: no plane) does not drop a free plane: 2 triangles and
        32 triangles are both recorded, with their area."""
        for split, n in ((1, 2), (4, 32)):
            m, cfg = synth_bridge.make(H=4.0, top_split=split)
            self.assertEqual(planes_of(device.read_device(m, cfg))[1], [{"z": 4.0, "triangles": n, "area_um2": 100.0}])

    def test_a_substrate_vertex_at_the_level_away_from_the_bridge_does_not_hide_it(self):
        """the rule reads the level's OWN triangles: one substrate tetrahedron with a vertex at z = 10 far from the bridge (a
        pedestal) leaves the bridge's top a free plane, of 2 triangles (not dropped by the count rule) or of 18 (not read
        as a plane with a substrate side)."""
        for split, n in ((1, 2), (3, 18)):
            with self.subTest(triangles=n):
                dev = device.read_device(*synth_bridge.make(H=10.0, top_split=split, pedestal=(-30.0, 25.0)))
                planes, free = planes_of(dev)
                self.assertEqual(planes, [{"z": 0.0, "facing": "up", "substrate_thickness": 10.0}])
                self.assertEqual([(p["z"], p["triangles"]) for p in free], [(10.0, n)])
                self.assertAlmostEqual(free[0]["area_um2"], 100.0, places=9)

    def test_a_leg_listed_from_the_top_is_not_a_triangle_of_the_free_plane(self):
        """only FLAT triangles make a level: legs whose first vertex lies on the top's level are neither counted nor in its
        area, nor do their feet on the ground make the top substrate-touched."""
        dev = device.read_device(*synth_bridge.make(H=10.0, leg_from_top=True))
        self.assertEqual(planes_of(dev)[1], [{"z": 10.0, "triangles": 2, "area_um2": 100.0}])

    def test_two_substrates_with_a_bridge_between(self):
        """a second chip (substrate above z = 12, 12 flat triangles on its face) and a bridge at z = 6 on the first: the two
        planes face up and down with their substrates, the bridge's level is the free plane."""
        m, cfg = synth_bridge.make(H=6.0, G=12.0, upper_cells=6)
        planes, free = planes_of(device.read_device(m, cfg))
        self.assertEqual(planes, [{"z": 0.0, "facing": "up", "substrate_thickness": 10.0},
                                  {"z": 12.0, "facing": "down", "substrate_thickness": 10.0}])
        self.assertEqual([p["z"] for p in free], [6.0])

    def test_a_substrate_level_of_fewer_than_ten_triangles_stays_unread(self):
        """the existing count rule, named: a substrate-touched level of 4 flat triangles (the second chip's face) is neither
        a plane nor a free plane; without a bridge the device has no free plane."""
        m, cfg = synth_bridge.make(G=12.0, upper_cells=2, bridge=False)
        self.assertEqual(planes_of(device.read_device(m, cfg)), ([{"z": 0.0, "facing": "up", "substrate_thickness": 10.0}],
                                                                 None))

    def test_a_plane_touching_substrate_on_part_of_its_area_is_a_plane(self):
        """the substrate ends at x = 0 (a die edge) and the metal of z = 0 overhangs it: the level is touched by substrate,
        so it is a plane facing up, not a free plane."""
        m, cfg = synth_bridge.make(H=10.0, die_x=0.0)
        planes, free = planes_of(device.read_device(m, cfg))
        self.assertEqual(planes, [{"z": 0.0, "facing": "up", "substrate_thickness": 10.0}])
        self.assertEqual([p["z"] for p in free], [10.0])

    def test_a_device_without_a_free_plane_has_no_free_plane_field(self):
        """a device whose every flat-metal level touches a substrate is read as before: no free_planes_json at all, so its
        saved device file is unchanged."""
        with tempfile.TemporaryDirectory() as d:
            path = os.path.join(d, "synth.msh")
            cfg = synth_mesh.write(path)
            dev = device.read_device(path, cfg)
        self.assertNotIn("free_planes_json", dev)
        self.assertEqual(len(json.loads(str(dev["planes_json"]))), 1)
        self.assertTrue(np.all(np.isfinite(dev["X"])))


if __name__ == "__main__":
    unittest.main()
