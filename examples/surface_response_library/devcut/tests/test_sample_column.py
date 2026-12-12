# Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
# SPDX-License-Identifier: Apache-2.0
"""P10BC-R102, R104 (1): THE BUILD LIST'S 20th COLUMN 'sample', one word a leg row (the run harness keeps a model's full
records whole when any of its rows is not '-'): 'count' the count check's leg, 'gap' the gap check's leg, 'level3' every row of
the third corner level's leg (thick-r4), '-' the corner levels r and r / 2; 'order' (an element-order leg) on no row of a 3D
build (P10BC-R38). Columns 18 (the leg's H1 unknowns) and 19 (the count check's forced class; empty on the other rows)
unchanged.
    run: python3 -m unittest discover -s examples/surface_response_library/devcut/tests -t examples/surface_response_library"""
import os
import sys
import tempfile
import unittest

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", ".."))
from devcut import build_library, buildlist, entry  # noqa: E402
from devcut.tests import synth_entry as se  # noqa: E402


class SampleColumn(unittest.TestCase):
    def test_the_words(self):
        legs = ("thick-r", "thick-r2", "thick-r4", buildlist.GAP_CHECK_LEG, buildlist.COUNT_CHECK_LEG)
        self.assertEqual([buildlist.sample_word(x) for x in legs], ["-", "-", "level3", "gap", "count"])
        self.assertEqual(build_library.GAP_CHECK_LEG, buildlist.GAP_CHECK_LEG)   # one spelling of the leg's name
        self.assertEqual(build_library.LEG_OF_LEVEL["cr4"], buildlist.THIRD_LEVEL_LEG)   # and of the third level's leg
        self.assertEqual(set(buildlist.SAMPLE_WORDS.values()), {"count", "gap", "level3", "order", "far"})   # 'order': B5's
        # legs; 'far': the far recipe's far check leg (a plan of today's recipe holds none)
        self.assertEqual({buildlist.sample_word(x) for x in buildlist.ORDER_LEGS}, {"order"})   # P10BC-R104 (3)

    def test_a_model_with_three_levels_and_its_gap_check_leg(self):
        with tempfile.TemporaryDirectory() as tmp:
            mdir, prob, _ = se.write_model(tmp, ("base", "cr2", "cr4"))
            lp = os.path.join(mdir, "lib", "legs.json")
            legs = entry.load(lp)["legs"]
            se.dump(lp, dict(entry.load(lp), legs=legs + [dict(legs[0], name=buildlist.GAP_CHECK_LEG)]))
            rows = buildlist.model_rows(mdir, "x", prob, "3d/k/p10b-recipe-7/s/THEORY")
            self.assertEqual([(r["name"], r["sample"]) for r in rows],
                             [("x-thick-r", "-"), ("x-thick-r2", "-"), ("x-thick-r4", "level3"), ("x-thick-gapcheck", "gap")])
            path = os.path.join(tmp, "build.tsv")
            buildlist.write(path, rows)
            with open(path) as f:
                fields = [line.rstrip("\n").split("\t") for line in f]
        self.assertEqual([len(x) for x in fields], [21] * 4)   # P10BC-R146 (4): column 21 the legs' solver
        self.assertEqual([x[17] for x in fields], [str(r["unknowns"]) for r in rows])        # column 18 as before
        self.assertEqual([x[18:] for x in fields], [["", "-", "MUMPS"]] * 2 + [["", "level3", "MUMPS"], ["", "gap", "MUMPS"]])
        self.assertEqual([x[:18] for x in fields], [[str(r[c]) for c in buildlist.COLUMNS] for r in rows])
