# Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
# SPDX-License-Identifier: Apache-2.0

"""limit/README.md: its worked example runs as written (code review MINOR-1)."""

import re
import sys
import unittest
from pathlib import Path

from limit import exponents

README = Path(__file__).resolve().parents[1] / "README.md"


def worked_example():
    """The README's one python block, as text."""
    blocks = re.findall(r"^```python\n(.*?)^```$", README.read_text(), re.M | re.S)
    if len(blocks) != 1:
        raise AssertionError("README.md must hold one python block, holds %d" % len(blocks))
    return blocks[0]


class WorkedExampleTest(unittest.TestCase):
    def test_the_worked_example_runs_and_serves_the_planted_limit(self):
        path, space = list(sys.path), {}
        try:
            exec(compile(worked_example(), str(README), "exec"), space)
        finally:
            sys.path[:] = path
        for t in ("SA", "MS", "MA"):
            with self.subTest(type=t):
                self.assertAlmostEqual(space["q"][t], 1.0, delta=1e-12)
                self.assertTrue(space["chk"][t]["pass"])
        self.assertEqual(space["rec"]["refused_types"], [])
        entry = space["e"]
        self.assertEqual(entry["LimitForm"], "THEORY")
        self.assertEqual(entry["Fabrication"]["SidewallAngle"], 80.0)
        own = exponents.type_rates(space["p"])
        self.assertEqual(
            entry["Exponents"], {t: {"Rate": r, "Point": x} for t, (r, x) in own.items()}
        )


if __name__ == "__main__":
    unittest.main()
