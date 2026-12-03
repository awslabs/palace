# Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
# SPDX-License-Identifier: Apache-2.0
"""F1-ZERO (ruling P10BC-R17): THE ONE CANONICAL ZERO of the cut's outputs. The writer leaves every float +0.0 where it
was -0.0 and every other value unchanged to the bit; the snap does the same for the cut's arrays."""
import math
import os
import sys
import tempfile
import unittest

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__)))))
from devcut import jsonio, localdev  # noqa: E402


class TestCanonicalZero(unittest.TestCase):
    def test_the_writer_writes_no_negative_zero_and_keeps_every_other_value(self):
        obj = {"a": [-0.0, 0.0, -1.5, 1e-300, -2], "b": {"c": -0.0, "d": (np.float64(-0.0), True, "x")}}
        with tempfile.TemporaryDirectory() as d:
            p = os.path.join(d, "f.json")
            jsonio.write_json(p, obj)
            with open(p) as f:
                text = f.read()
        self.assertEqual(text, '{"a": [0.0, 0.0, -1.5, 1e-300, -2], "b": {"c": 0.0, "d": [0.0, true, "x"]}}')

    def test_the_snap_leaves_no_negative_zero(self):
        x = localdev.snap(np.array([[-0.0, -1e-9, 3e-7], [1.25e-6, -0.0, -2.0]]))
        self.assertFalse(np.any((x == 0.0) & np.signbit(x)))
        self.assertEqual(x.tolist(), [[0.0, 0.0, 0.0], [1e-6, 0.0, -2.0]])
        self.assertTrue(math.copysign(1.0, float(localdev.snap(-0.0))) > 0)


if __name__ == "__main__":
    unittest.main()
