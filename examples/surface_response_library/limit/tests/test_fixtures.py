# Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
# SPDX-License-Identifier: Apache-2.0

"""limit/tests/fixtures: every fixture is listed in its README with the sha256 it has."""

import hashlib
import re
import unittest
from pathlib import Path

FIXTURES = Path(__file__).resolve().parent / "fixtures"


class FixturesTest(unittest.TestCase):
    def test_every_fixture_is_listed_with_its_sha256(self):
        listed = dict(
            re.findall(
                r"^\| (\S+) \| ([0-9a-f]{64}) \|",
                (FIXTURES / "README.md").read_text(),
                re.M,
            )
        )
        present = sorted(p.name for p in FIXTURES.iterdir() if p.name != "README.md")
        self.assertEqual(sorted(listed), present)
        for name, sha in listed.items():
            with self.subTest(name=name):
                self.assertEqual(
                    hashlib.sha256((FIXTURES / name).read_bytes()).hexdigest(), sha
                )


if __name__ == "__main__":
    unittest.main()
