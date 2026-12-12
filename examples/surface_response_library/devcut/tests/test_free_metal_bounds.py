# Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
# SPDX-License-Identifier: Apache-2.0
"""FREE-STANDING METAL, THE BOUNDS OF ITS READINGS: the free-metal refusal reads the box's open interior (metal only touching a
wall is outside) on the window's FINAL box (after its walls move); the cut's local device carries the free planes apart from
its planes; the build's FREE-PLANE record is written by the step that ends it, and prepare reads it NOT-BUILT."""
import json
import os
import tempfile
import unittest
from unittest import mock

import numpy as np
from shapely.geometry import box as sbox

from devcut import build, cut, device, localdev, prepare, recipe, window
from devcut.tests import synth_bridge

R = 1.9


class FreeMetalBounds(unittest.TestCase):
    def test_metal_touching_the_box_wall_only_is_not_inside(self):
        """a box whose wall x = 10 holds the leg x = 10 and the top's edge: the open interior meets no bridge triangle."""
        dev = device.read_device(*synth_bridge.make(H=10.0, L=10.0))
        window.free_metal_refusal(dev, dev["X"], sbox(10.0, -5.0, 20.0, 10.0), -10.0, 30.0, 10.0)
        with self.assertRaisesRegex(window.FreeMetalError, r"^FREE-METAL: 4 triangles .* at the depth rung 10 R$"):
            window.free_metal_refusal(dev, dev["X"], sbox(9.0, -5.0, 20.0, 10.0), -10.0, 30.0, 10.0)

    def test_the_refusal_reads_the_final_box(self):
        """the walls moved 3 um outward (place_walls) bring the leg x = 15 into the box: FREE-METAL; on the first box (its
        wall at x = 13.38) the leg lies outside."""
        dev = device.read_device(*synth_bridge.make(H=10.0, L=15.0))
        P = synth_bridge.strip_problem(dev, 2.5, R)
        with tempfile.TemporaryDirectory() as t:
            d = os.path.join(t, "m")
            cut.cut_problem(localdev.Device(dev), P, d, "m")
            args = (os.path.join(d, "device.npz"), os.path.join(d, "row.json"), 0, os.path.join(d, "w"), cut.PAD_UM, R)
            window.main(*args[:3], os.path.join(d, "w0"), *args[4:])
            moved = lambda sev, x0, x1, y0, y1, lo, hi: ((x0, x1, y0, y1 + 3.0), {"x0": 0, "x1": 0, "y0": 0, "y1": 1}, None)  # noqa
            with mock.patch.object(window, "place_walls", side_effect=moved), \
                    self.assertRaisesRegex(window.FreeMetalError, r"^FREE-METAL: 2 triangles .* at the depth rung 3 R$"):
                window.main(*args)

    def test_the_cut_keeps_the_free_planes_apart_from_its_planes(self):
        dev = device.read_device(*synth_bridge.make(H=10.0, L=20.0))
        with tempfile.TemporaryDirectory() as t:
            d = os.path.join(t, "m")
            cut.cut_problem(localdev.Device(dev), synth_bridge.strip_problem(dev, 2.5, R), d, "m")
            with np.load(os.path.join(d, "device.npz")) as z:
                got = json.loads(str(z["planes_json"])), json.loads(str(z["free_planes_json"]))
        self.assertEqual(got, (json.loads(str(dev["planes_json"])), json.loads(str(dev["free_planes_json"]))))
        self.assertEqual([p["z"] for p in got[0]], [0.0])

    def test_the_free_plane_record_is_written_by_the_step_that_ends_it(self):
        """build_at_depth (it 'returns and writes MODEL_DIR/build.json') on a claim on the free plane: build.json on disk,
        NOT-BUILT FREE-PLANE, and prepare's reading of it MESH-GATE FREE-PLANE."""
        dev = device.read_device(*synth_bridge.make(H=10.0, L=20.0))
        with tempfile.TemporaryDirectory() as t:
            d = os.path.join(t, "m")
            cut.cut_problem(localdev.Device(dev), dict(synth_bridge.strip_problem(dev, 2.5, R), z0=10.0), d, "m")
            rec = build.build_at_depth(d, R, "PLAIN", list(recipe.PROFILE_OF_RECORD), (), False, recipe.DEPTH_LADDER_R[0], [])
            with open(os.path.join(d, "build.json")) as f:
                disk = json.load(f)
            self.assertEqual((rec["cause"], disk["cause"], disk["built"]), ("FREE-PLANE", "FREE-PLANE", False))
            self.assertEqual(prepare.not_built(d)[:2], ("MESH-GATE", "FREE-PLANE"))


if __name__ == "__main__":
    unittest.main()
