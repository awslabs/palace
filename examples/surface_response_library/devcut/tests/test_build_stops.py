# Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
# SPDX-License-Identifier: Apache-2.0
"""A MESH WORKER IS STOPPED HOWEVER ITS BUILD ENDS (devcut.build.build_at_depth): at one worker of the samples step a
stop (keys.stepend.Stopped, a SystemExit) that lands while a forced build's mesher runs ends the build with the mesher
stopped before the check sample's folder is removed (devcut.samples.check_fit): no mesher is left and no folder is
made again after the step (the mesher's stand-in writes in the folder until it is stopped)."""
import os
import subprocess
import sys
import tempfile
import time
import unittest
from unittest import mock

from devcut import build, cut, mesh, samples
from keys import stepend

WRITER = ("import os, sys, time\nwhile True:\n    os.makedirs(os.path.join(sys.argv[1], 'mesh'), exist_ok=True)\n"
          "    open(os.path.join(sys.argv[1], 'mesh', 'w.txt'), 'w').write('x')\n    time.sleep(0.05)\n")


class MesherStoppedOnEveryEnd(unittest.TestCase):
    def test_a_stop_while_the_mesher_runs_leaves_no_mesher_and_no_folder(self):
        seen, log = {}, open(os.devnull, "w")
        self.addCleanup(log.close)

        def a_build(started, mdir, *args, **kwargs):   # the build's worker started, then the step's stop
            w = mesh.Worker(log)
            started.append(w)
            w.p = seen["p"] = subprocess.Popen([sys.executable, "-c", WRITER, mdir])
            t0 = time.time()
            while not os.path.exists(os.path.join(mdir, "mesh", "w.txt")) and time.time() - t0 < 30:
                time.sleep(0.05)
            raise stepend.Stopped(stepend.SIGTERM_RC)

        P = {"R": 1.0, "page_kind": "PLAIN", "profile_list": []}
        with tempfile.TemporaryDirectory() as t, \
                mock.patch.object(cut, "cut_problem", lambda dev, P, mdir, name: os.makedirs(mdir)), \
                mock.patch.object(build, "_build_at_depth", a_build), \
                mock.patch.object(build, "build_model", lambda mdir, *a, **k: build.build_at_depth(mdir)):
            with self.assertRaises(stepend.Stopped):
                samples.check_fit(None, P, t, "m", 0, {})
            self.assertIsNotNone(seen["p"].poll())   # stopped (and waited for) before the folder's removal
            time.sleep(0.5)
            self.assertEqual(os.listdir(t), [])
