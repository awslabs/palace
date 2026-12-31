# Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
# SPDX-License-Identifier: Apache-2.0
"""THE WORKER PROCESSES OF A PLAN-PHASE STEP (keys.workers): every job's result comes back once, in any order, under 'fork'
and under 'spawn' with its start function; an error of a job is raised in the step by its type and words; a result that
cannot come back is WorkerError; a worker killed while jobs wait ends the step as WorkerDied within the watch time (never
a wait without end); the step ends without waiting for the jobs no worker took; NO PROCESS IS LEFT (each worker's and its
children's ends read from the process table, /proc) after a dead worker, after a job's error, and after the parent killed
alone by SIGKILL or SIGTERM."""
import os
import signal
import subprocess
import sys
import tempfile
import threading
import time
import unittest
from multiprocessing import get_context
from unittest import mock

from keys import stepend
from keys import workers as W

_SEEN = {}


def square(job):
    time.sleep(0.002 * (job % 3))
    return job, job * job


def start(word):
    _SEEN["word"] = word


def word_of(job):
    return job, _SEEN.get("word")


def refuse(job):
    if job == 7:
        raise ValueError("JOB: seven is refused")
    return job


def unsendable(job):
    return lambda: job


def slow(job):
    time.sleep(0.2)
    return os.getpid()


class Workers(unittest.TestCase):
    def test_every_result_once_in_any_order_under_fork_and_spawn(self):
        with W.Workers(3, square) as w:
            self.assertEqual(sorted(w.run(range(40))), [(k, k * k) for k in range(40)])
            self.assertEqual(sorted(w.run(range(5))), [(k, k * k) for k in range(5)])   # the same workers again
        with W.Workers(2, word_of, "spawn", start, ("started",)) as w:
            self.assertEqual(sorted(w.run(range(6))), [(k, "started") for k in range(6)])

    def test_an_error_of_a_job_and_a_result_that_cannot_come_back(self):
        with W.Workers(2, refuse) as w, self.assertRaises(ValueError) as x:
            list(w.run(range(10)))
        self.assertEqual(str(x.exception), "JOB: seven is refused")
        with W.Workers(2, unsendable) as w, self.assertRaises(W.WorkerError):
            list(w.run(range(3)))

    def test_a_killed_worker_ends_the_step_by_name_within_the_watch_time(self):
        with mock.patch.object(W, "WATCH_S", 0.2), W.Workers(2, slow) as w:
            threading.Timer(0.3, lambda: os.kill(w.procs[0].pid, signal.SIGKILL)).start()
            t0 = time.time()
            with self.assertRaises(W.WorkerDied) as x:
                list(w.run(range(30)))
            self.assertTrue(str(x.exception).startswith("WORKER-DIED"), str(x.exception))
            self.assertLess(time.time() - t0, 10.0)

    def test_the_step_ends_without_waiting_for_the_jobs_no_worker_took(self):
        t0 = time.time()
        with W.Workers(2, slow) as w:
            next(iter(w.run(range(2000))))
        self.assertLess(time.time() - t0, 10.0)
        self.assertTrue(all(not p.is_alive() for p in w.procs))


def alive(pid):
    """PID a process that has not ended (one ended but not yet waited for, a zombie, has ended)."""
    try:
        with open("/proc/%d/stat" % pid) as f:
            return f.read().rsplit(")", 1)[1].split()[0] not in ("Z", "X")
    except (FileNotFoundError, ProcessLookupError):
        return False


def started(d, n):
    """the [worker, child] pids of the N jobs of DIR D that have started their child (waits for them, at most 30 s)."""
    t0 = time.time()
    while len([f for f in os.listdir(d) if f.endswith(".pid")]) < n and time.time() - t0 < 30:
        time.sleep(0.05)
    out = []
    for f in sorted(f for f in os.listdir(d) if f.endswith(".pid")):
        with open(os.path.join(d, f)) as g:
            out += [int(x) for x in g.read().split()]
    return out


def with_child(job):
    """a job of DIR D that starts a child process (the mesher's stand-in, asleep), names it in D/<worker pid>.pid, then
    sleeps ('busy'), or once N jobs have started theirs: kills its own worker ('die') or raises ('raise')."""
    d, what, n = job
    c = subprocess.Popen([sys.executable, "-c", "import time; time.sleep(600)"])
    with open(os.path.join(d, "%d.new" % os.getpid()), "w") as f:
        f.write("%d %d" % (os.getpid(), c.pid))
    os.replace(os.path.join(d, "%d.new" % os.getpid()), os.path.join(d, "%d.pid" % os.getpid()))
    if what != "busy":
        started(d, n)
        if what == "die":
            os.kill(os.getpid(), signal.SIGKILL)
        raise ValueError("JOB: refused once every job has its child")
    time.sleep(600)


def parent_of_busy_workers(d):
    """a step's stand-in: two workers, each in a job that has started a child; it waits to be killed."""
    with W.Workers(2, with_child) as w:
        list(w.run([(d, "busy", 2), (d, "busy", 2)]))


@unittest.skipUnless(os.path.isdir("/proc/self"), "the process table is read from /proc (Linux)")
class NoProcessLeft(unittest.TestCase):
    def gone(self, pids):
        t0 = time.time()
        while any(alive(p) for p in pids) and time.time() - t0 < 15:
            time.sleep(0.1)
        left = [p for p in pids if alive(p)]
        for p in left:                                  # a failing case leaves nothing: those processes' own groups
            try:
                g = os.getpgid(p)
                os.killpg(g, signal.SIGKILL) if g != os.getpgrp() else os.kill(p, signal.SIGKILL)
            except OSError:
                pass
        self.assertEqual(left, [], "processes of the step left on the host")

    def test_after_a_dead_worker_and_after_a_job_s_error(self):
        for what, error in (("die", W.WorkerDied), ("raise", ValueError)):
            with self.subTest(what=what), tempfile.TemporaryDirectory() as d:
                with mock.patch.object(W, "WATCH_S", 0.2), W.Workers(3, with_child) as w:
                    with self.assertRaises(error):
                        list(w.run([(d, "busy", 3), (d, "busy", 3), (d, what, 3)]))
                pids = started(d, 3)
                self.assertEqual(len(pids), 6)          # three workers and the child each started
                self.gone(pids)

    def test_after_the_parent_killed_alone_by_sigkill_and_by_sigterm(self):
        for sig in (signal.SIGKILL, signal.SIGTERM):
            with self.subTest(sig=sig.name), tempfile.TemporaryDirectory() as d:
                p = get_context("fork").Process(target=parent_of_busy_workers, args=(d,))
                p.start()
                pids = started(d, 2)
                self.assertEqual(len(pids), 4)
                os.kill(p.pid, sig)                     # the parent alone: its workers are in groups of their own
                p.join()
                self.gone(pids)


def dies_alone(job):
    """a job that ends its worker at once (no child: its group is empty once the worker is waited for) or sleeps."""
    if job == "die":
        os._exit(9)
    time.sleep(600)


class Recorded:
    """the parent's kills of groups and its waits that reap (os.waitpid; os.waitid without WNOWAIT), in their order."""

    def __init__(self):
        self.calls, self.killpg, self.waitpid, self.waitid = [], os.killpg, os.waitpid, os.waitid

    def kill(self, pgid, sig):
        self.calls.append(("killpg", pgid))
        return self.killpg(pgid, sig)

    def wait(self, pid, options):
        out = self.waitpid(pid, options)
        out[0] and self.calls.append(("reaped", out[0]))
        return out

    def waitid_(self, idtype, ident, options):
        out = self.waitid(idtype, ident, options)
        out is not None and not options & os.WNOWAIT and self.calls.append(("reaped", out.si_pid))
        return out

    def patches(self):
        return [mock.patch.object(os, n, f) for n, f in (("killpg", self.kill), ("waitpid", self.wait),
                                                         ("waitid", self.waitid_))]


@unittest.skipUnless(os.path.isdir("/proc/self"), "the process table is read from /proc (Linux)")
class OnlyHeldIdsKilled(unittest.TestCase):
    def run_patched(self, rec, body):
        ps = rec.patches()
        [p.start() for p in ps]
        try:
            return body()
        finally:
            [p.stop() for p in ps]

    def test_each_group_killed_before_its_worker_is_waited_for_its_child_included(self):
        rec = Recorded()
        with tempfile.TemporaryDirectory() as d, mock.patch.object(W, "WATCH_S", 0.2):
            def body():
                w = W.Workers(2, with_child)
                with self.assertRaises(W.WorkerDied):
                    list(w.run([(d, "busy", 2), (d, "die", 2)]))
                w.close()
                return w
            w = self.run_patched(rec, body)
            pids = started(d, 2)
            for p in w.procs:   # the kill of its group, then its one wait (the watch waited for none)
                self.assertEqual([c for c in rec.calls if c[1] == p.pid], [("killpg", p.pid), ("reaped", p.pid)])
            NoProcessLeft.gone(self, pids)   # the dead worker's child, left in its group, killed with it

    def test_a_worker_waited_for_before_close_is_never_signalled(self):
        rec = Recorded()
        with mock.patch.object(W, "WATCH_S", 0.2):
            def body():
                w = W.Workers(2, dies_alone)
                with self.assertRaises(W.WorkerDied) as x:
                    list(w.run(["die", 600]))
                self.assertIn("exit code 9", str(x.exception))
                dead = [p for p in w.procs if p.exitcode is not None]   # someone waits for it: its id is free
                w.close()
                return dead
            dead = self.run_patched(rec, body)
        self.assertEqual(len(dead), 1)
        self.assertNotIn(("killpg", dead[0].pid), rec.calls)


@unittest.skipUnless(os.path.isdir("/proc/self"), "the process table is read from /proc (Linux)")
class InheritedIgnoredSigchld(unittest.TestCase):
    """the step started with SIGCHLD ignored, as a launcher's SIG_IGN survives exec (the kernel then waits for a child at
    its end, so its id is free at once): the Workers set it to its default."""

    def test_a_dead_worker_keeps_its_id_until_close_and_its_child_is_killed(self):
        before = signal.signal(signal.SIGCHLD, signal.SIG_IGN)
        self.addCleanup(signal.signal, signal.SIGCHLD, before)
        with tempfile.TemporaryDirectory() as d, mock.patch.object(W, "WATCH_S", 0.2):
            w = W.Workers(2, with_child)
            default = signal.getsignal(signal.SIGCHLD) is signal.SIG_DFL
            with self.assertRaises(W.WorkerDied):
                list(w.run([(d, "busy", 2), (d, "die", 2)]))
            dead = [p for p in w.procs if W._exit_code(p) is not None]
            held = [W._held(p) for p in dead]   # ended, not waited for: its id still the step's
            w.close()
            NoProcessLeft.gone(self, started(d, 2))   # the dead worker's child, left in its group, killed with it
            self.assertEqual((default, held), (True, [True]))


class MadeInTheMainThread(unittest.TestCase):
    def test_workers_made_in_another_thread_are_refused_by_name(self):
        out = {}

        def make():
            try:
                W.Workers(1, square)
            except RuntimeError as x:
                out["x"] = str(x)
        t = threading.Thread(target=make, name="helper")
        t.start()
        t.join()
        self.assertTrue(out.get("x", "").startswith("WORKERS-THREAD:"), out)
        self.assertIn("helper", out["x"])


@unittest.skipUnless(os.path.isdir("/proc/self"), "the process table is read from /proc (Linux)")
class AStopAsTheyStart(unittest.TestCase):
    def test_the_workers_started_are_killed_and_waited_for_then_the_stop_is_raised(self):
        cls = get_context("spawn").Process
        real, begun = cls.start, []

        def start_then_stop(p):   # a stop that lands as the second spawned worker has started, before the third
            real(p)
            begun.append(p)
            if len(begun) == 2:
                raise stepend.Stopped(stepend.SIGTERM_RC)
        with mock.patch.object(cls, "start", start_then_stop), self.assertRaises(stepend.Stopped):
            W.Workers(3, word_of, "spawn", start, ("started",))
        ended = [(p.exitcode is not None, alive(p.pid)) for p in begun]
        [(p.kill(), p.join()) for p in begun if p.exitcode is None]   # a failing case leaves none
        self.assertEqual(ended, [(True, False)] * 2)
