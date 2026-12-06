# Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
# SPDX-License-Identifier: Apache-2.0
"""THE RULE VERSION OF THE BUILDERS (rulings RV-R1, RV-R2 (b)): "10a-19i", the class statement 10a under round 19i's rules,
one value in the 3D builder (devcut.entry.RULE_VERSION, stamped into every entry), the problem reader
(keys.problem3d.RULE_VERSION) and the sections' library (sections2d.buildlist takes devcut's). THE ENTRY STEP IS THE GUARD:
devcut.entry.write_entry refuses by the word RULE-VERSION a store whose index (process-library.json) carries another
RuleVersion (the rules before round 19i's, "10a", among them), as the product refuses such an index at load; the index of
the builders' own value passes to the next check."""
import json
import os
import shutil
import sys
import tempfile
import unittest

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__)))))
from devcut import entry  # noqa: E402
from devcut.tests.test_build_library import twins  # noqa: E402
from keys import problem3d  # noqa: E402
from sections2d import buildlist  # noqa: E402


class RuleVersion(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.mkdtemp()
        self.v1, self.v2 = twins(self.tmp)

    def tearDown(self):
        shutil.rmtree(self.tmp, ignore_errors=True)

    def test_one_value_in_every_builder(self):
        self.assertEqual(entry.RULE_VERSION, "10a-19i")
        self.assertEqual(problem3d.RULE_VERSION, entry.RULE_VERSION)
        self.assertIs(buildlist.RULE_VERSION, entry.RULE_VERSION)

    def test_the_entry_step_refuses_a_store_index_of_another_rule_version(self):
        store = os.path.join(self.tmp, "store")
        target = os.path.join(store, "3d", "k", "r", "p", "NONE", "b0001")
        os.makedirs(store)
        for version, refused in (("10a", True), ("10b", True), (None, True), ("10a-19i", False)):
            index = {"MatchingRadius": 1.9}
            if version is not None:
                index["RuleVersion"] = version
            with open(os.path.join(store, "process-library.json"), "w") as f:
                json.dump(index, f)
            with self.subTest(version=version):
                try:
                    entry.write_entry(self.v2, {}, [], "/nonexistent/drive/basis.npz", target)
                    word, why = None, ""
                except (entry.InputRefused, OSError, KeyError, ValueError) as x:   # later inputs absent: another refusal
                    word, why = str(x).split(":")[0], str(x)
                self.assertEqual(word == "RULE-VERSION", refused, why)
                if refused:
                    self.assertIn("RuleVersion %r is not the builders' '10a-19i'" % version, why)
        self.assertFalse(os.path.exists(target) or os.path.exists(target + ".partial"))


if __name__ == "__main__":
    unittest.main()
