# Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
# SPDX-License-Identifier: Apache-2.0

"""THE SHARED FRAME FIXTURE, the builder's side (P6 design note 7.6 (f); rulings P6-R28 (3),
P6-R76 Q5): rule F1 (frame.py) and the box (cut.py's numbers, localdev's snap) re-made on
the seven synthetic cases of test/data/identificationv2/frame/cases.json equal the stored
expected values exactly; the product's FrameF1 and KRecordOf read the same file
(test/unit/test-identificationv2keys.cpp). A change of either side's rule fails its own
suite before the two drift.
"""

import importlib.util
import json
import os
import unittest

ROOT = os.path.normpath(
    os.path.join(os.path.dirname(os.path.abspath(__file__)), *[os.pardir] * 4)
)
MAKER = os.path.join(ROOT, "test", "identificationv2", "frame", "make_frame.py")
DATA = os.path.join(ROOT, "test", "data", "identificationv2", "frame", "cases.json")


def _maker():
    spec = importlib.util.spec_from_file_location("make_frame", MAKER)
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


class TestFrameFixture(unittest.TestCase):
    def test_stored_cases_remade(self):
        with open(DATA) as f:
            stored = f.read()
        self.assertEqual(_maker().text(), stored)

    def test_cases_cover_the_rule(self):
        with open(DATA) as f:
            cases = json.load(f)["cases"]
        got = {c["name"]: c["expected"] for c in cases}
        self.assertEqual(len(got), 7)
        self.assertEqual(got["F3-chord"]["axis"], "chord")
        self.assertEqual(got["F4-equal-bins"]["axis"], "layout")
        self.assertGreater(got["F5-symmetric"]["ties"], 0)
        self.assertNotEqual(got["F1-manhattan"]["M"], got["F2-turned-30"]["M"])


if __name__ == "__main__":
    unittest.main()
