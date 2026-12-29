# Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
# SPDX-License-Identifier: Apache-2.0
"""THE WORKER PROCESSES OF A PLAN-PHASE STEP (keys.workers): every job's result comes back once, in any order, under 'fork'
and under 'spawn' with its start function; an error of a job is raised in the step by its type and words; a result that
cannot come back is WorkerError; a worker killed while jobs wait ends the step as WorkerDied within the watch time (never
a wait without end); the step ends without waiting for the jobs no worker took."""
import os
import signal
import threading
import time
import unittest
from unittest import mock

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
