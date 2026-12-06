# Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
# SPDX-License-Identifier: Apache-2.0
"""THE STORE'S INDEX TEMPLATE BY A COMMAND (devcut.index_template; rulings T20-R1 (2), P10BC-R155 (3); gap T2; MINORS-OWED
130): written once by 'build_library index-template', its fields from the code that stamps the entries (no hand-written
field), the matching radius written as the profile's literal 1.9; the tree's reference copy of the tool of record reads an
index made from it READ, and the entry writer's first entry in that store (a version-2 entry at two levels, THEORY, on the
synthetic model) is accepted by the tool's stamp checks."""
import contextlib
import io
import json
import os
import shutil
import tempfile
import unittest

from devcut import build_library as BL, entry, index_template, recipe
from devcut.tests import test_entry_v2 as V2
from limit.profile import MATCHING_RADIUS_UM

REF = V2.REF


class IndexTemplate(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.mkdtemp()

    def tearDown(self):
        shutil.rmtree(self.tmp, ignore_errors=True)

    def command(self, *argv):
        out = io.StringIO()
        with contextlib.redirect_stdout(out):
            rc = BL.main(["index-template"] + list(argv))
        return rc, out.getvalue().splitlines()

    def test_made_by_the_command_once_with_the_radius_literal_and_the_one_rule_version(self):
        f = os.path.join(self.tmp, "t.json")
        rc, out = self.command("--out", f)
        self.assertEqual((rc, out[-1].split()[:2]), (0, ["INDEX-TEMPLATE", "OK"]))
        with open(f) as g:
            text = g.read()
        self.assertIn('"MatchingRadius": 1.9,', text)
        self.assertNotIn("1.9000000000000001", text)
        t = json.loads(text)
        self.assertEqual((t["MatchingRadius"].hex(), t["RuleVersion"], t["LimitForm"]["form"], t["ModeCount"], t["Test"]),
                         (MATCHING_RADIUS_UM.hex(), entry.RULE_VERSION, recipe.LIMIT_FORM, recipe.MODE_COUNT, False))
        self.assertEqual(self.command("--out", f)[0], 2)                    # written once
        self.assertTrue(index_template.template(test=True)["Test"])

    def test_an_index_from_it_reads_and_the_writers_first_entry_is_accepted(self):
        store = os.path.join(self.tmp, "store")
        os.makedirs(store)
        index_template.write(os.path.join(store, "process-library.json"))   # the harness's first_index copies it so
        idx, out = REF.read_library(store, developer=False)
        self.assertEqual(out, {})                                            # the index alone: READ, nothing listed
        word, name, sha, _ = V2.Version2.write(self, levels=("base", "cr2"))  # the writer's first entry into that store
        self.assertEqual(word, "STORED")
        idx["Entries3D"].append(dict(REF.index_row(store, name), served=True))
        with open(os.path.join(store, "process-library.json"), "w") as f:
            json.dump(idx, f, indent=1, sort_keys=True)
        self.assertEqual(REF.read_library(store, developer=False)[1], {name: "READ"})
        idx["MatchingRadius"] = 19 * 0.1                                     # MINORS-OWED 130: 1.9000000000000001
        with open(os.path.join(store, "process-library.json"), "w") as f:
            json.dump(idx, f)
        self.assertEqual(REF.read_library(store, developer=False)[1][name], "REFUSED STAMP")


if __name__ == "__main__":
    unittest.main()
