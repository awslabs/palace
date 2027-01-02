# Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
# SPDX-License-Identifier: Apache-2.0
"""THE FILL BY OPTION THROUGH THE ONE COMMAND (devcut.prepare --fill, the plan step's --fill; devcut.buildlist.fill_rows):
the three states of the list's est_min (not asked; asked and as measured; asked and not as measured), each with its one
line in the plan step's line and in prepare.json; not asked, or asked where the fill was not measured, the list is the
upper minutes' byte for byte."""
import json
import os
import sys
import unittest
from unittest import mock

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__)))))
from devcut import buildlist  # noqa: E402
from devcut.tests.test_prepare import PlanFixture  # noqa: E402

NOT_ASKED = "UPPER: the fill not asked (--fill)"


class FillOption(PlanFixture):
    def prepared(self, name, extra=()):
        """(the PLAN lines, prepare.json's est_min, the list's bytes with its folder named <M>) of one prepare."""
        os.makedirs(os.path.join(self.tmp, name))
        rc, out, M = self.run_prepare(self.plain[0], M=os.path.join(self.tmp, name, "m%d" % self.plain[0]), extra=extra)
        self.assertEqual((rc, out[-1].split()[0]), (0, "PREPARED"), out[-3:])
        with open(os.path.join(M, "prepare.json")) as f:
            said = json.load(f)["est_min"]
        with open(os.path.join(M, "build-list.tsv"), "rb") as f:
            text = f.read().replace(os.path.join(self.tmp, name).encode(), b"<M>")
        return [x for x in out if x.startswith("PLAN OK ")], said, text

    def test_not_asked_the_upper_minutes_and_the_line(self):
        plan, said, text = self.prepared("off")
        self.assertEqual((len(plan), said), (1, NOT_ASKED))
        self.assertTrue(plan[0].endswith(" EST-MIN " + NOT_ASKED), plan[0])
        for r in (x.split("\t") for x in text.decode().splitlines()):   # the upper minutes, to 0.1 min as before
            self.assertEqual(float(r[9]), round(float(r[9]), 1))
            self.assertEqual(r[20], "MUMPS")

    def test_asked_where_not_measured_the_same_bytes_with_the_reason(self):
        _, _, upper = self.prepared("off")
        plan, said, text = self.prepared("asked", ["--fill"])
        self.assertEqual((said, text), ("UPPER: no fill law for MUMPS", upper))
        self.assertTrue(plan[0].endswith(" EST-MIN UPPER: no fill law for MUMPS"), plan[0])

    def test_asked_and_as_measured_est_min_is_the_fill_and_no_other_column_moves(self):
        _, _, upper = self.prepared("off")
        rows = [x.split("\t") for x in upper.decode().splitlines()]
        recipe, node_class = rows[0][15].split("/")[2], "%s:%d" % (buildlist.INSTANCE, buildlist.RANKS)
        law = {"k_s": 11.76, "p": 1.1353, "recipe": recipe, "node_class": node_class}
        with mock.patch.dict(buildlist.FILL_LAW, {"MUMPS": law}):        # a row measured on the fixture's legs
            plan, said, text = self.prepared("measured", ["--fill"])
            want = [str(round(buildlist.fill_minutes("MUMPS", int(r[17])), 2)) for r in rows]
        self.assertEqual(said, "FILL: MUMPS, recipe %s, node class %s: those it was measured on" % (recipe, node_class))
        self.assertTrue(plan[0].endswith(" EST-MIN " + said), plan[0])
        got = [x.split("\t") for x in text.decode().splitlines()]
        self.assertEqual([r[9] for r in got], want)
        self.assertEqual([r[:9] + r[10:] for r in got], [r[:9] + r[10:] for r in rows])
        self.assertNotEqual(want, [r[9] for r in rows])


if __name__ == "__main__":
    unittest.main()
