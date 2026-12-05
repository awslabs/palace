# Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
# SPDX-License-Identifier: Apache-2.0
"""P10BC-R80 (2): THE GAP CHECK LEG ON A SAMPLE of the junction-gap class (devcut.buildlist.gap_check_sample, the steps
gapsample and plan --gap-sample, the entry's NOT SAMPLED record): the positions 0, 8, 16, ... of a chip's class models in
build order and the narrowest gap's first model; the plan drops the leg of a model not sampled and records why; without a
sample the leg stays; the entry of a model not sampled is stored with the cause NOT SAMPLED, one without that record is
refused (GAP-CHECK)."""
import contextlib
import io
import json
import os
import shutil
import tempfile
import unittest

from devcut import build_library as bl, buildlist, entry
from devcut.tests import synth_entry as se

CLASS = ("base", "cr2", "gapcheck")   # a synthetic class model: its gap check mesh's box at gap 0.2 um (synth_entry)
SCALE = {"SA": 1.0, "MS": 1.0, "MA": 1.0}


def run(argv):
    """(exit code, the printed lines) of the command."""
    out = io.StringIO()
    with contextlib.redirect_stdout(out):
        rc = bl.main(argv)
    return rc, out.getvalue().splitlines()


def legs_planned(mdir):
    with open(os.path.join(mdir, "build-list.tsv")) as f:
        return [r.split("\t")[0] for r in f]


class GapCheckSample(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.mkdtemp(prefix="p10i-gapsample-")

    def tearDown(self):
        shutil.rmtree(self.tmp, ignore_errors=True)

    def test_every_eighth_class_model_in_build_order_and_the_narrowest_gap(self):
        g = [0.3] * 20
        g[13] = 0.1
        self.assertEqual(buildlist.gap_check_sample(g), {0, 8, 16, 13})
        g[13], g[8] = 0.3, 0.1                     # the narrowest already an eighth: nothing more
        self.assertEqual(buildlist.gap_check_sample(g), {0, 8, 16})
        self.assertIn(16, buildlist.gap_check_sample([0.3] * 17))   # MINOR-5 (P10BC-R86): the stride's last block at
        self.assertIn(8, buildlist.gap_check_sample([0.3] * 9))     # n = 1 mod 8 is kept
        self.assertEqual(buildlist.gap_check_sample([0.2, 0.1, 0.1]), {0, 1})   # a tie: the first in build order
        self.assertEqual(buildlist.gap_check_sample([]), set())
        self.assertEqual(len(buildlist.gap_check_sample([0.2] * 64)), 8)
        self.assertEqual((buildlist.GAP_SAMPLE_EVERY, buildlist.GAP_SAMPLE_RULE[:13]), (8, "P10BC-R80 (2)"))

    def test_the_plan_drops_the_leg_of_a_model_not_sampled_and_records_why(self):
        m = [se.write_model(os.path.join(self.tmp, k), CLASS, gap_scale=SCALE)[:2] for k in ("a", "b", "c")]
        plain = se.write_model(os.path.join(self.tmp, "p"), ("base", "cr2"))[0]        # not of the class: not in the sample
        s = os.path.join(self.tmp, "sample.json")
        rc, out = run(["gapsample", m[0][0], plain, m[1][0], "--out", s])
        self.assertEqual((rc, out[-1]), (0, "GAPSAMPLE OK - class=2 sampled=1 of models=3"))
        with open(s) as f:
            rows = json.load(f)["models"]
        self.assertEqual([(os.path.basename(os.path.dirname(r["model"])), r["order"], r["gap_um"], r["sampled"])
                          for r in rows], [("a", 0, 0.2, True), ("b", 1, 0.2, False)])
        for (mdir, prob), sampled in zip(m[:2], (True, False)):
            rc, out = run(["plan", "--model", mdir, "--problem", prob, "--prefix", "x", "--form", "THEORY",
                           "--gap-sample", s])
            self.assertEqual(rc, 0, out)
            self.assertEqual(legs_planned(mdir), ["x-thick-r", "x-thick-r2"] + (["x-thick-gapcheck"] if sampled else []))
            rec = entry.load(os.path.join(mdir, entry.GAP_CHECK_PLAN))
            self.assertEqual((rec["sampled"], rec["cause"]), (sampled, None if sampled else "NOT SAMPLED"))
        rc, out = run(["plan", "--model", m[2][0], "--problem", m[2][1], "--prefix", "x", "--form", "THEORY"])
        self.assertEqual(legs_planned(m[2][0])[-1], "x-thick-gapcheck")             # no sample given: the leg stays
        self.assertFalse(os.path.exists(os.path.join(m[2][0], entry.GAP_CHECK_PLAN)))
        d = se.write_model(os.path.join(self.tmp, "d"), CLASS, gap_scale=SCALE)[:2]                 # a class model the sample lacks
        rc, out = run(["plan", "--model", d[0], "--problem", d[1], "--prefix", "y", "--form", "THEORY", "--gap-sample", s])
        self.assertEqual((rc, "GAP-SAMPLE" in out[-1]), (2, True))


if __name__ == "__main__":
    unittest.main()
