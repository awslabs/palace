# Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
# SPDX-License-Identifier: Apache-2.0
"""THE BOX TOLERANCE OF THE DEVICE'S METAL (devcut.device.device_metal, P10BC-R121 MINOR-2): a metal face is EXTERIOR when
its three vertices lie within tol x max(1, extent) of one plane of the mesh's bounding box (tol 1e-9, the product's
BuildDeviceMetal), else CHAIN metal. On a block of extent 2 um the bar is 2e-9 um: a film 1.9e-9 above the bottom plane
(or below the top) is exterior, one 2.1e-9 off it is chain metal; 1.9e-9 is above tol itself, so the case pins the
max(1, extent) scale too."""
import os
import sys
import types
import unittest

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__)))))
from devcut import device  # noqa: E402

CONFIG = {"Boundaries": {"PEC": {"Attributes": [5, 6, 7, 8]}}}


def block(films):
    """the corners of the block [0, 2]^3 (no face) and one PEC triangle a film: [(attribute, z)]."""
    X = [[x, y, z] for x in (0.0, 2.0) for y in (0.0, 2.0) for z in (0.0, 2.0)]
    tri, trit = [], []
    for a, z in films:
        tri.append([len(X), len(X) + 1, len(X) + 2])
        X += [[0.5, 0.5, z], [1.5, 0.5, z], [0.5, 1.5, z]]
        trit.append(a)
    return types.SimpleNamespace(xyz=np.array(X), tri=np.array(tri), trit=np.array(trit))


class BoxTolerance(unittest.TestCase):
    def test_a_film_within_the_scaled_tolerance_is_exterior_beyond_it_chain_metal(self):
        dm = device.device_metal(CONFIG, block([(5, 1.9e-9), (6, 2.1e-9), (7, 2.0 - 1.9e-9), (8, 2.0 - 2.1e-9)]))
        self.assertEqual(dm["exterior"].tolist(), [True, False, True, False])
        self.assertEqual(dm["chain"].tolist(), [False, True, False, True])
        self.assertEqual(dm["on_box"].tolist(), [True, False, True, False])

    def test_the_scale_is_the_extent_not_the_bare_tolerance(self):
        self.assertGreater(1.9e-9, 1e-9 * 1.0)            # beyond tol x 1: exterior only by the extent's scale
        dm = device.device_metal(CONFIG, block([(5, 1.9e-9)]), tol=1e-9)
        self.assertTrue(dm["exterior"][0])
        self.assertFalse(device.device_metal(CONFIG, block([(5, 1.9e-9)]), tol=0.9e-9)["exterior"][0])


if __name__ == "__main__":
    unittest.main()
