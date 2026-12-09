# Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
# SPDX-License-Identifier: Apache-2.0
"""THE RULE VERSION THE BUILDERS RAN WITH (MINORS-OWED 156, P10BC-R176 (2), R183 (3)): every build record
(MODEL_DIR/build.json, devcut.build) carries stamps.rule_version = devcut.entry.RULE_VERSION, on a built model and on every
early NOT-BUILT path, so the run harness's comparison of the store's index with the builders' has a field to read
(MODEL_DIR/build.json stamps.rule_version, the form its roll reads); the entry keeps it in its build record
(records/build.json: build.stamps.rule_version) beside its own compared stamp (entry.json stamps.rule_version): its test
is tests/test_entry.py's test_the_entry_keeps_the_build_records_rule_version."""
import json
import os
import shutil
import tempfile
import unittest
from unittest import mock

from devcut import build, entry, records

PROFILE = [0.1, 0.05, 90.0, 0.0, 0.0]


def harness_stamp(bj):
    """the run harness's reading of a build record's stamp (v1/harness/sprrun/roll.py, the roll's pre-flight)."""
    return (bj.get("stamps") or {}).get("rule_version")


class BuildRecordStamp(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.mkdtemp(prefix="p10ibr-rv-")

    def tearDown(self):
        shutil.rmtree(self.tmp, ignore_errors=True)

    def on_disk(self):
        with open(os.path.join(self.tmp, "build.json")) as f:
            return json.load(f)

    def test_a_refused_gmsh_build_carries_the_rule_version(self):
        refused = records.GmshRefused("GMSH: the mesh worker's Gmsh 4.15.4 is not the lock file's gmsh==4.15.2")
        with mock.patch.object(build.gates, "DeviceIndex"), mock.patch.object(build.window, "main"), \
                mock.patch.object(build.mesh, "base_and_retry", side_effect=refused):
            rec = build.build_model(self.tmp, 1.9, "PLAIN", PROFILE)
        self.assertEqual(rec["cause"], "GMSH")
        self.assertEqual(rec["stamps"]["rule_version"], entry.RULE_VERSION)
        self.assertEqual(harness_stamp(self.on_disk()), entry.RULE_VERSION)
        self.assertIn("gmsh", self.on_disk()["stamps"])          # the gmsh update keeps the rule version beside it

    def test_a_profile_refusal_before_any_mesh_carries_the_rule_version(self):
        rec = build.build_model(self.tmp, 1.9, "PLAIN", [0.1, 0.05, 90.0, 0.0])   # four numbers: PROFILE
        self.assertEqual((rec["cause"], rec["built"]), ("PROFILE", False))
        self.assertEqual(harness_stamp(self.on_disk()), entry.RULE_VERSION)

    def test_the_stamp_is_the_entry_writers_constant_not_a_copy(self):
        with mock.patch.object(build, "RULE_VERSION", "test-rule-x"):
            build.build_model(self.tmp, 1.9, "PLAIN", [0.1])
        self.assertEqual(harness_stamp(self.on_disk()), "test-rule-x")
        self.assertIs(build.RULE_VERSION, entry.RULE_VERSION)


if __name__ == "__main__":
    unittest.main()
