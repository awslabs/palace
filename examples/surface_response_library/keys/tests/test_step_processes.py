# Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
# SPDX-License-Identifier: Apache-2.0
"""NO PROCESS OF A PLAN-PHASE STEP IS LEFT ON THE HOST after it fails or is stopped: the samples step (forked workers) and
the sections plan step (spawned workers), each run as a command (keys.tests.step_child) whose two units have started a
child process, after a dead worker, a unit's own error, a full disk, and the step's process killed alone by SIGKILL or
stopped by SIGTERM (then its words: STOPPED, the END line rc=143). HOW THE PROCESSES ARE FOUND: the step is started with
a marker of its own in its environment (STEP_PROCESS_MARK=<a random token>), which every process of it inherits (its
workers, their children, the spawn context's resource tracker); the process table is read for it (/proc/<pid>/environ:
a process of another user is not readable, and is not the step's). A case's clean-up kills what it finds by those
processes' own process groups, never by a name and never its own group."""
import os
import signal
import subprocess
import sys
import tempfile
import time
import unittest
import uuid

LIBRARY = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
MARK = "STEP_PROCESS_MARK"


def marked(token):
    """the pids of the processes whose environment holds MARK=TOKEN (a zombie, ended, has an empty one)."""
    want, out = ("%s=%s" % (MARK, token)).encode(), []
    for p in [p for p in os.listdir("/proc") if p.isdigit()]:
        try:
            with open("/proc/%s/environ" % p, "rb") as f:
                if want in f.read().split(b"\0"):
                    out.append(int(p))
        except OSError:
            pass
    return out


def described(pids):
    out = []
    for p in pids:
        try:
            with open("/proc/%d/cmdline" % p, "rb") as f:
                out.append("%d %s" % (p, f.read().replace(b"\0", b" ").decode()[:120]))
        except OSError:
            pass
    return out


@unittest.skipUnless(os.path.isdir("/proc/self"), "the process table is read from /proc (Linux)")
class NoProcessLeft(unittest.TestCase):
    def run_step(self, step, what, sig=None):
        """(rc, stdout lines, the step's processes left 20 s after its end)."""
        token = uuid.uuid4().hex
        with tempfile.TemporaryDirectory() as d:
            env = dict(os.environ, STEP_CHILD="%s:%s:%s" % (step, what, d), OMP_NUM_THREADS="1", **{MARK: token})
            with open(os.path.join(d, "stdout"), "w") as said:   # a file: a process left behind holds no pipe open
                p = subprocess.Popen([sys.executable, "-B", "-m", "keys.tests.step_child"], cwd=LIBRARY, env=env,
                                     stdout=said, stderr=subprocess.DEVNULL, start_new_session=True)
            try:
                if sig is not None:
                    t0, pids = time.time(), os.path.join(d, "pids")
                    while time.time() - t0 < 60 and not (os.path.isdir(pids) and
                                                         len([f for f in os.listdir(pids) if f.endswith(".pid")]) >= 2):
                        time.sleep(0.05)
                    os.kill(p.pid, sig)                    # the step's own process alone
                p.wait(timeout=120)
                t0 = time.time()
                while marked(token) and time.time() - t0 < 20:
                    time.sleep(0.1)
                with open(os.path.join(d, "stdout")) as f:
                    return p.returncode, f.read().splitlines(), described(marked(token))
            finally:
                p.poll() is None and os.killpg(p.pid, signal.SIGKILL)
                for q in marked(token):                    # never left by a passing case: their own groups killed
                    try:
                        g = os.getpgid(q)
                        g != os.getpgrp() and os.killpg(g, signal.SIGKILL)
                    except OSError:
                        pass

    def test_the_samples_step_and_the_sections_plan_step_after_every_failure(self):
        word = {"samples": "SAMPLES", "planfile": "PLANFILE"}
        for step in ("samples", "planfile"):
            for what, sig, rc, said in (("dead", None, 1, "FAILED WORKER-DIED"), ("error", None, 1, "FAILED RuntimeError"),
                                        ("full", None, 2, "FAILED DISK-FULL"), ("wait", signal.SIGKILL, -9, None),
                                        ("wait", signal.SIGTERM, 143, "STOPPED SIGTERM")):
                with self.subTest(step=step, what=what, sig=sig):
                    got, lines, left = self.run_step(step, what, sig)
                    self.assertEqual(left, [], "processes of the step left on the host")
                    self.assertEqual(got, rc, lines)
                    if said is None:                       # killed: no END line
                        self.assertFalse(any(x.startswith("STEP ") for x in lines), lines)
                        continue
                    self.assertTrue(lines[-2].startswith("%s %s" % (word[step], said)), lines)
                    self.assertRegex(lines[-1], r"^STEP %s END rc=%d done=\d+ total=\d+ wall=\d+$" % (step, rc))
