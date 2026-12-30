# Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
# SPDX-License-Identifier: Apache-2.0
"""HOW A PLAN-PHASE STEP ENDS WHEN A STOP LANDS AT ITS END (keys.stepend; devcut.samples, sections2d.planfile), each
command run with the stop planted at a line of its own (keys.tests.planted): a stop at the first line of the step's
finally still ends with ONE END line, rc 143 and the process's exit code alike, after its STOPPED word; a stop at the END
line's own line is ignored there (the line is printed with the step's own rc)."""
import json
import os
import subprocess
import sys
import tempfile
import unittest

LIB = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
FINALLY_FIRST, END_LINE = "stepend.hold_stops()", 'stepend.print_end("'


def planted(module, needle, sig, args):
    """(exit code, stdout lines) of MODULE's command run with SIG planted at NEEDLE's line."""
    p = subprocess.run([sys.executable, "-B", "-m", "keys.tests.planted", module, needle, sig] + args, cwd=LIB,
                       capture_output=True, text=True, timeout=300)
    return p.returncode, p.stdout.splitlines()


def refused_samples(t):
    """the samples step's arguments on a plan dir whose samples.json exists (REFUSED SAMPLES-EXISTS, rc 2)."""
    with open(os.path.join(t, "samples.json"), "w") as f:
        json.dump({}, f)
    return ["--plan-dir", t, "--device", os.path.join(t, "device.npz")]


def refused_planfile(t):
    """the sections plan step's arguments with an existing --out (REFUSED-INPUT, rc 2)."""
    out = os.path.join(t, "PLAN.json")
    with open(out, "w") as f:
        f.write("{}\n")
    return ["--stations", t, "--record", t, "--out", out]


class StopAtTheEnd(unittest.TestCase):
    STEPS = (("devcut.samples", "samples", "SAMPLES", refused_samples),
             ("sections2d.planfile", "planfile", "PLANFILE", refused_planfile))

    def test_a_stop_as_the_finally_begins_ends_with_one_end_line_rc_143(self):
        for module, name, word, args in self.STEPS:
            with self.subTest(step=name), tempfile.TemporaryDirectory() as t:
                rc, out = planted(module, FINALLY_FIRST, "TERM", args(t))
                ends = [x for x in out if x.startswith("STEP %s END " % name)]
                self.assertEqual((rc, len(ends)), (143, 1), out)
                self.assertTrue(ends[0].startswith("STEP %s END rc=143 " % name) and out[-1] == ends[0], out)
                self.assertTrue(out[-2].startswith("%s STOPPED SIGTERM" % word), out)

    def test_a_stop_at_the_end_line_is_ignored_there(self):
        for module, name, word, args in self.STEPS:
            with self.subTest(step=name), tempfile.TemporaryDirectory() as t:
                rc, out = planted(module, END_LINE, "TERM", args(t))
                self.assertEqual((rc, [x.split()[:4] for x in out if " END " in x]),
                                 (2, [["STEP", name, "END", "rc=2"]]), out)
                self.assertTrue(out[-2].startswith(word + " REFUSED"), out)
