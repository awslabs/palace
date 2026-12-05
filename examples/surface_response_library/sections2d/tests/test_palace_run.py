# Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
# SPDX-License-Identifier: Apache-2.0

"""B3 (design sec-scale 3): palace_run.run raises Launch when Palace did not run."""

import json
import os
import sys
import tempfile
import time
import unittest

from sections2d import palace_run as PR


def config(d, out="post"):
    path = os.path.join(d, "leg.json")
    with open(path, "w") as f:
        json.dump({"Problem": {"Output": out}}, f)
    return path


def stand_in(d, body):
    """A launcher stand-in: python running BODY (argv: ranks, binary, configuration)."""
    path = os.path.join(d, "launch.py")
    with open(path, "w") as f:
        f.write("import json, os, sys\n" + body)
    return (sys.executable, "-B", path)


class LaunchTest(unittest.TestCase):
    def test_no_record_or_a_stale_one_is_launch_a_fresh_one_is_palace_s_end(self):
        with tempfile.TemporaryDirectory() as d:
            cfg = config(d)
            os.makedirs(os.path.join(d, "post"))
            old = os.path.join(d, "post", "palace.json")
            with open(old, "w") as f:
                f.write("{}")
            os.utime(old, (time.time() - 3600, time.time() - 3600))  # an earlier run's record
            with self.assertRaises(PR.Launch) as got:
                PR.run(cfg, "palace", 1, stand_in(d, "sys.exit(255)\n"))
            self.assertEqual(got.exception.rc, 255)
            write = "open(os.path.join('post', 'palace.json'), 'w').write('{}')\nsys.exit(1)\n"
            rc, wall, gb = PR.run(cfg, "palace", 1, stand_in(d, write))  # Palace started, then ended: no Launch
            self.assertEqual(rc, 1)
            os.utime(old, (time.time() - 3600, time.time() - 3600))
            with self.assertRaises(PR.Launch) as got:  # MINOR-6 (P10S-R4): exit 0 without Palace is LAUNCH too
                PR.run(cfg, "palace", 1, stand_in(d, "sys.exit(0)\n"))
            self.assertEqual(got.exception.rc, 0)

    def test_a_launcher_killed_by_a_signal_before_palace_is_launch(self):  # the review's X1
        with tempfile.TemporaryDirectory() as d:
            with self.assertRaises(PR.Launch) as got:
                PR.run(config(d), "palace", 1, stand_in(d, "import signal\nos.kill(os.getpid(), signal.SIGKILL)\n"))
            self.assertEqual(got.exception.rc, -9)

    def test_a_launcher_that_cannot_start_is_launch_with_no_code(self):
        with tempfile.TemporaryDirectory() as d:
            with self.assertRaises(PR.Launch) as got:
                PR.run(config(d), "palace", 4, ("/nonexistent/mpirun", "-n"))
            self.assertIsNone(got.exception.rc)
            self.assertIn("the launcher did not start", str(got.exception))


if __name__ == "__main__":
    unittest.main()
