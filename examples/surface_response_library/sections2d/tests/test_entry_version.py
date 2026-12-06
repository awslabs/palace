# Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
# SPDX-License-Identifier: Apache-2.0

"""P10BC-R142 (1): ONE DEFAULT ENTRY VERSION, devcut.recipe.ENTRY_VERSION (2), read by the sections' commands as by
the 3D family's; version 1 by each command's --entry-version 1; a build list's entry column and a node command of
another version: REFUSED-INPUT (ENTRY-VERSION) before any claim. Synthetic sections only."""

import os
import tempfile
import unittest

from devcut import recipe as DR
from devcut.entry import RULE_VERSION
from sections2d import build as B
from sections2d import buildlist as BL
from sections2d import node_build as N
from sections2d import planfile as PF
from sections2d import store as ST
from sections2d.tests import test_node_build as TN
from sections2d.tests import test_planfile as TP
from sections2d.tests.test_build import chip


class OneDefault(unittest.TestCase):
    def test_the_recipe_s_one_definition_is_every_default_of_the_sections(self):
        self.assertEqual(DR.ENTRY_VERSION, 2)
        self.assertFalse(hasattr(ST, "ENTRY_VERSION"))  # no second constant
        lib = ST.Library("THEORY", B.LEVELS_UM, RULE_VERSION)
        got = (B.Recipe().entry_version, lib.entry_version, BL.library().entry_version, BL.library(1).entry_version)
        self.assertEqual(got, (2, 2, 2, 1))
        self.assertEqual((ST.recipe_version_of(2), ST.recipe_version_of(1)), ("p10a-2.2.0", "p10a-2.1.0"))
        with self.assertRaises(ValueError):
            BL.library(3)

    def test_the_list_s_entry_column_names_the_version_of_its_command(self):
        with tempfile.TemporaryDirectory() as tmp:
            st_dir, rec_dir = TP.station_files(tmp)
            plan = os.path.join(tmp, "PLAN.json")
            self.assertEqual(TP.run(PF.main, ["--stations", st_dir, "--record", rec_dir, "--out", plan])[0], 0)
            for name, extra, version in (("default", [], 2), ("one", ["--entry-version", "1"], 1),
                                         ("two", ["--entry-version", "2"], 2)):
                out = os.path.join(tmp, name, "SECTIONS.tsv")
                os.makedirs(os.path.dirname(out))
                rc, said = TP.run(BL.main, ["--stations", st_dir, "--record", rec_dir, "--plan", plan, "--out", out] + extra)
                self.assertEqual(rc, 0, said)
                rows = BL.read(out)
                self.assertGreaterEqual(len(rows), 2)
                self.assertEqual({r["entry"].split("/")[2] for r in rows}, {ST.recipe_version_of(version)}, name)


class NodeCommandVersion(unittest.TestCase):
    def test_a_row_of_another_version_is_refused_by_name_before_any_claim(self):
        with tempfile.TemporaryDirectory() as tmp:
            smp = chip()
            one = TN.write_row(tmp, 0, smp, entry=ST.parent_of(smp, BL.library(1)))  # a version-1 list's row
            two = TN.write_row(tmp, 1, smp)  # the default list's row: version 2
            store, work = os.path.join(tmp, "store"), os.path.join(tmp, "work")
            for row, extra, listed, built in ((one, [], 1, 2), (two, ["--entry-version", "1"], 2, 1)):
                rc, line, _ = TN.node(TN.args(row, store, work) + extra)
                self.assertEqual((rc, line.split(" (")[0]), (2, "ENTRY REFUSED-INPUT - -"), line)
                self.assertIn("(ENTRY-VERSION: the list's entry ", line)
                self.assertIn("is a version-%d entry; this command builds version %d" % (listed, built), line)
                self.assertFalse(os.path.exists(store) or os.path.exists(work))  # nothing claimed, nothing made
            self.assertEqual(N.read_row(one, BL.library(1))[0]["model"], "0")  # the same versions: read
            self.assertEqual(N.read_row(two, BL.library())[0]["model"], "1")
            with self.assertRaises(N.RowRefused) as c:  # a version the builders do not name: the column check
                N.read_row(TN.write_row(tmp, 2, smp, entry="sections/x/p10a-9.9.9/s/THEORY"), BL.library())
            self.assertIn("ROW: entry ", str(c.exception))


if __name__ == "__main__":
    unittest.main()
