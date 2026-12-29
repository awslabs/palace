# Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
# SPDX-License-Identifier: Apache-2.0
"""THE LAST LINE OF A STEP OF THE PLAN PHASE (keys.stepend): its form; a name of no step refused; the pooled preflight and
the 3D plan end with it (rc 0 with their files written: done of total their own units; a refusal: rc 2, done 0) after
their own OK or REFUSED line. (devcut's device and samples steps and sections2d's planfile and buildlist: their tests.)"""
import contextlib
import io
import os
import re
import tempfile
import time
import unittest

from keys import plan3d as PL
from keys import poolpreflight as PP
from keys import stepend
from keys.tests.test_cover3d import moved
from keys.tests.test_poolpreflight import preflight


def lines(main, argv):
    out = io.StringIO()
    with contextlib.redirect_stdout(out):
        rc = main(argv)
    return rc, out.getvalue().splitlines()


class StepEnd(unittest.TestCase):
    def test_the_form_and_a_name_of_no_step(self):
        self.assertEqual(stepend.end_line("samples", 0, 7, 9, time.time() - 12.4), "STEP samples END rc=0 done=7 total=9 wall=12")
        with self.assertRaises(ValueError):
            stepend.end_line("prepare", 0, 1, 1, time.time())

    def test_the_pooled_preflight_and_the_3d_plan_end_with_it(self):
        with tempfile.TemporaryDirectory() as t:
            c1 = preflight(os.path.join(t, "c1"), [moved(0, 0.0, weight=1000), moved(2, 0.05, weight=7)])
            c2 = preflight(os.path.join(t, "c2"), [moved(0, 0.0, weight=2500), moved(1, 0.1, weight=11)],
                           mesh_sha256="2" * 64, config_sha256="3" * 64)
            pool, plan = os.path.join(t, "pool"), os.path.join(t, "plan")
            rc, said = lines(PP.main, ["--set", "chip1", c1, "--set", "chip2", c2, "--out", pool])
            self.assertEqual((rc, said[-2].split()[:2]), (0, ["POOLPREFLIGHT", "OK"]))
            self.assertRegex(said[-1], r"^STEP poolpreflight END rc=0 done=1 total=1 wall=\d+$")
            rc, said = lines(PP.main, ["--set", "chip1", c1, "--set", "chip2", os.path.join(t, "none"), "--out",
                                       os.path.join(t, "pool2")])
            self.assertEqual((rc, said[-2].split()[:2]), (2, ["POOLPREFLIGHT", "REFUSED-INPUT"]))
            self.assertRegex(said[-1], r"^STEP poolpreflight END rc=2 done=0 total=1 wall=\d+$")
            rc, said = lines(PL.main, ["--preflight", pool, "--out", plan])
            n = sum(map(int, re.findall(r"'(?:corner|window)': (\d+)", said[-2])))   # new= of the OK line
            self.assertEqual((rc, said[-2].split()[:2]), (0, ["PLAN3D", "OK"]))
            self.assertRegex(said[-1], r"^STEP plan3d END rc=0 done=%d total=%d wall=\d+$" % (n, n))
            rc, said = lines(PL.main, ["--preflight", pool, "--out", plan])
            self.assertEqual((rc, said[-2].split()[:2]), (2, ["PLAN3D", "REFUSED"]))
            self.assertRegex(said[-1], r"^STEP plan3d END rc=2 done=0 total=0 wall=\d+$")
