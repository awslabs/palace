# Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
# SPDX-License-Identifier: Apache-2.0
"""THE SECTIONS' ENTRY STEP IS THE GUARD OF THE RULE VERSION (rulings RV-R1, RV-R2 (b)): store.write_build refuses by the
word RULE-VERSION (ENTRY REFUSED-INPUT, nothing written) to store a section into a store whose index (process-library.json)
carries another RuleVersion than the builders' one value (devcut.entry.RULE_VERSION, "10a-19i"): the rules before round
19i's ("10a"), another one, none; the index of the builders' value passes to the build's own checks (here: its absent
work directory). RV-R4 (the review's MINOR-1): a Library of another rule version is refused the same way, whatever the
store's index; the production library (sections2d.buildlist.library) passes."""
import json
import os
import shutil
import tempfile
import unittest

from devcut.entry import RULE_VERSION
from sections2d import buildlist as BL
from sections2d import store as ST
from sections2d.tests.test_build import LEVELS


class StoreRuleVersion(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.mkdtemp()
        self.store, self.work = os.path.join(self.tmp, "store"), os.path.join(self.tmp, "work")
        os.makedirs(self.store)

    def tearDown(self):
        shutil.rmtree(self.tmp, ignore_errors=True)

    def write(self, version):
        index = {} if version is None else {"RuleVersion": version}
        with open(os.path.join(self.store, "process-library.json"), "w") as f:
            json.dump(index, f)
        return ST.write_build(self.store, self.work, ST.Library("THEORY", LEVELS, RULE_VERSION), rank=0)

    def test_the_builders_value_is_round_19is(self):
        self.assertEqual(RULE_VERSION, "10a-19i")
        self.assertIs(ST.RULE_VERSION, RULE_VERSION)

    def test_a_store_index_of_another_rule_version_is_refused_by_name(self):
        for version in ("10a", "10b", None):
            with self.subTest(version=version):
                line, row = self.write(version)
                self.assertTrue(line.startswith("ENTRY REFUSED-INPUT - - (RULE-VERSION: the store's index "), line)
                self.assertIn("RuleVersion %r is not the builders' '10a-19i'" % version, line)
                self.assertIsNone(row)
                self.assertEqual(os.listdir(self.store), ["process-library.json"])

    def test_the_index_of_the_builders_value_passes_to_the_next_check(self):
        with self.assertRaises(FileNotFoundError):   # the build's record: the work directory is absent
            self.write("10a-19i")

    def test_a_library_of_another_rule_version_is_refused_by_name(self):  # RV-R4: the review's MINOR-1
        for index in (None, RULE_VERSION):  # an empty store; a store of the builders' value
            if index:
                with open(os.path.join(self.store, "process-library.json"), "w") as f:
                    json.dump({"RuleVersion": index}, f)
            for version in ("10a", "10b"):
                with self.subTest(index=index, version=version):
                    library = ST.Library("THEORY", LEVELS, version)
                    line, row = ST.write_build(self.store, self.work, library, rank=0)
                    self.assertEqual(line, "ENTRY REFUSED-INPUT - - (RULE-VERSION: the library's %r is not the "
                                           "builders' '10a-19i')" % version)
                    self.assertIsNone(row)
                    self.assertEqual(os.listdir(self.store), ["process-library.json"] if index else [])

    def test_the_production_library_passes_to_the_next_check(self):  # sections2d.buildlist's, at both versions
        for version in (1, 2):
            with self.subTest(version=version), self.assertRaises(FileNotFoundError):
                ST.write_build(self.store, self.work, BL.library(version), rank=0)


if __name__ == "__main__":
    unittest.main()
