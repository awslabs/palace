# Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
# SPDX-License-Identifier: Apache-2.0
"""THE SECTIONS PLAN RESUMABLE AND PARALLEL (sections2d.plan: ResumeRecord, the weight pass's jobs and its spawned workers'
store, the greedy's saved state; sections2d.planfile's resume directory and END line), on synthetic sections: the plan is
today's (nproc 1, no resume directory) at 1, 2 and 3 workers with and without one; a plan stopped inside its weight pass or
its greedy and started again gives today's plan to its stats; the store's ball is the Finder's for every problem; another
binding is refused by name; the command's file is the same after its process group is killed and the step started again."""
import io
import json
import os
import random
import shutil
import signal
import tempfile
import time
import unittest
from multiprocessing import get_context
from unittest import mock

import numpy as np

from sections2d import plan as PL
from sections2d import planfile as PF
from keys import stepend
from keys import workers as W
from keys.tests import fulldisk
from sections2d.tests.test_cover_ref import T_R
from sections2d.tests.test_plan import population
from sections2d.tests.test_planfile import station_files


class Stop(Exception):
    """a stop planted inside the plan (as a kill would stop it)."""


def plain(res):
    """a plan's result without its run's own fields."""
    return dict(res, record={k: v for k, v in res["record"].items() if k not in PF.RUN_FIELDS})


class Resume(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory()
        self.ms, self.sh, self.w = population(n=90, seed=11)

    def tearDown(self):
        self.tmp.cleanup()

    def today(self):
        return plain(PL.plan(self.ms, self.sh, self.w, T_R))

    def test_the_plan_is_today_s_at_one_two_and_three_workers_with_and_without_a_resume_directory(self):
        want = self.today()
        self.assertGreater(want["record"]["stats"]["recomputed"], 0)
        with mock.patch.object(PL, "WEIGHT_JOB", 7):   # many jobs
            for nproc in (1, 2, 3):
                for d in (None, os.path.join(self.tmp.name, "r%d" % nproc)):
                    with self.subTest(nproc=nproc, resume=d is not None):
                        self.assertEqual(plain(PL.plan(self.ms, self.sh, self.w, T_R, nproc=nproc, resume_dir=d)), want)

    def test_the_store_s_ball_is_the_finder_s_for_every_problem(self):
        f = PL.Finder(self.ms)
        d = PL.write_store(os.path.join(self.tmp.name, "store"), f, np.asarray(self.w), np.zeros(len(self.w), bool), T_R)
        PL.store_open(d)
        for i in range(len(self.ms)):
            self.assertEqual(PL._store_ball(i).tolist(), f.ball(i, T_R).tolist())
        self.assertEqual(PL._store_keys((0, len(self.ms)))[1].tolist(),
                         PL.weight_pass(f, np.asarray(self.w), np.zeros(len(self.w), bool), T_R).tolist())

    def test_a_stop_in_the_weight_pass_or_in_the_greedy_then_a_restart_gives_today_s_plan(self):
        want, ball0, pass0 = self.today(), PL.Finder.ball, PL.weight_pass
        balls = want["record"]["stats"]["balls"]
        self.assertGreater(balls, 6)
        for where, after in (("weights", 40), ("greedy", 2), ("greedy", balls - 3)):
            st = {"phase": None, "calls": 0, "stop": True}

            def ball(f, i, r_R):
                st["calls"] += 1
                if st["stop"] and st["phase"] == where and st["calls"] > after:
                    raise Stop(where)
                return ball0(f, i, r_R)

            def weight_pass(*a, **k):
                st.update(phase="weights", calls=0)
                out = pass0(*a, **k)
                st.update(phase="greedy", calls=0)
                return out
            d = os.path.join(self.tmp.name, "%s-%d" % (where, after))
            with self.subTest(where=where, after=after), mock.patch.object(PL, "WEIGHT_JOB", 5), \
                    mock.patch.object(PL, "EVERY_S", 0.0), mock.patch.object(PL.Finder, "ball", ball), \
                    mock.patch.object(PL, "weight_pass", weight_pass):
                with self.assertRaises(Stop):
                    PL.plan(self.ms, self.sh, self.w, T_R, resume_dir=d)
                self.assertTrue(os.path.isfile(os.path.join(d, "greedy.npz" if where == "greedy" else "weights-0-5.npy")))
                st["stop"] = False
                self.assertEqual(plain(PL.plan(self.ms, self.sh, self.w, T_R, resume_dir=d)), want)

    def test_a_resume_directory_of_other_inputs_is_refused_by_name(self):
        d = os.path.join(self.tmp.name, "r")
        PL.plan(self.ms, self.sh, self.w, T_R, resume_dir=d)
        with self.assertRaises(ValueError) as x:
            PL.plan(self.ms, self.sh, self.w + 1, T_R, resume_dir=d)
        self.assertTrue(str(x.exception).startswith("PLAN-RESUME"), str(x.exception))

    def test_the_record_s_removal_takes_its_binding_last_and_work_without_a_binding_is_refused_by_name(self):
        d, gone = os.path.join(self.tmp.name, "r"), []
        PL.plan(self.ms, self.sh, self.w, T_R, resume_dir=d)   # a finished plan's record (the step removes it)
        rm, tree = os.remove, shutil.rmtree
        with mock.patch.object(os, "remove", lambda p: (gone.append(os.path.basename(p)), rm(p))), \
                mock.patch.object(shutil, "rmtree", lambda p, **k: (gone.append(os.path.basename(p)), tree(p, **k))):
            PL.remove_record(d)
        self.assertEqual((gone[-2:], os.path.exists(d)), (["binding.json", "r"], False))
        PL.plan(self.ms, self.sh, self.w, T_R, resume_dir=d)
        os.remove(os.path.join(d, "binding.json"))   # a removal cut short with its binding first: work, no binding
        with self.assertRaises(ValueError) as x:
            PL.plan(self.ms, self.sh, self.w + 1, T_R, resume_dir=d)
        self.assertTrue(str(x.exception).startswith("PLAN-RESUME") and "no binding.json" in str(x.exception))


def slowed_plan(ms, sh, w, d, nproc):
    """plan.plan in a process group of its own, each plan distance of this process slowed, the greedy's state saved at
    every choice."""
    os.setsid()
    real = PL.within
    with mock.patch.object(PL, "within", lambda *a, **k: (time.sleep(0.002), real(*a, **k))[1]), \
            mock.patch.object(PL, "EVERY_S", 0.0), mock.patch.object(PL, "WEIGHT_JOB", 5), \
            mock.patch("sys.stderr", new_callable=io.StringIO):
        PL.plan(ms, sh, w, T_R, nproc=nproc, resume_dir=d)
    os._exit(0)


class Killed(unittest.TestCase):
    def test_three_kills_at_marks_of_the_resume_record_then_the_end_give_today_s_plan(self):
        ms, sh, w = population(n=90, seed=11)
        want = plain(PL.plan(ms, sh, w, T_R))
        with tempfile.TemporaryDirectory() as tmp:
            d = os.path.join(tmp, "PLAN.json" + PF.RESUME_SUFFIX)
            greedy, seen = os.path.join(d, "greedy.npz"), {}
            marks = [lambda: any(f.startswith("weights-") for f in os.listdir(d)), lambda: os.path.isfile(greedy),
                     lambda: os.stat(greedy).st_mtime_ns != seen["greedy"]]   # the restarted greedy has gone on
            for k, (mark, nproc) in enumerate(zip(marks, (1, 1, 2))):
                seen["greedy"] = os.stat(greedy).st_mtime_ns if os.path.isfile(greedy) else None
                p = get_context("fork").Process(target=slowed_plan, args=(ms, sh, w, d, nproc))
                p.start()
                t0 = time.time()
                while time.time() - t0 < 30 and p.is_alive() and not (os.path.isdir(d) and mark()):
                    time.sleep(0.002)
                time.sleep(random.random() * 0.02)
                self.assertTrue(p.is_alive(), "the plan ended before kill %d" % k)
                os.killpg(p.pid, signal.SIGKILL)
                p.join()
            self.assertEqual(plain(PL.plan(ms, sh, w, T_R, nproc=3, resume_dir=d)), want)


class Command(unittest.TestCase):
    def test_the_file_its_end_line_and_no_resume_directory_left(self):
        with tempfile.TemporaryDirectory() as tmp:
            st_dir, rec_dir = station_files(tmp)
            args, out = ["--stations", st_dir, "--record", rec_dir, "--out"], os.path.join(tmp, "PLAN.json")
            os.makedirs(out + PF.RESUME_SUFFIX)    # a stopped call's directory, nothing in it yet
            said = io.StringIO()
            with mock.patch("sys.stdout", said), mock.patch("sys.stderr", new_callable=io.StringIO):
                self.assertEqual(PF.main(args + [out, "--nproc", "2"]), 0)
            self.assertFalse(os.path.exists(out + PF.RESUME_SUFFIX))
            lines, n = said.getvalue().splitlines(), json.load(open(out))["record"]["members"]
            self.assertTrue(lines[-2].startswith("PLANFILE OK "), lines)
            self.assertRegex(lines[-1], r"^STEP planfile END rc=0 done=%d total=%d wall=\d+$" % (n, n))
            with mock.patch("sys.stdout", said), mock.patch("sys.stderr", new_callable=io.StringIO):
                self.assertEqual(PF.main(args + [out]), 2)
            self.assertRegex(said.getvalue().splitlines()[-1], r"^STEP planfile END rc=2 done=0 total=0 wall=\d+$")


class FullDisk(unittest.TestCase):
    def test_a_full_disk_is_disk_full_rc_2_no_temporary_file_left_and_the_next_call_ends_the_file(self):
        with tempfile.TemporaryDirectory() as tmp:
            st_dir, rec_dir = station_files(tmp)
            args = ["--stations", st_dir, "--record", rec_dir, "--out"]
            with mock.patch("sys.stdout", new_callable=io.StringIO), mock.patch("sys.stderr", new_callable=io.StringIO):
                self.assertEqual(PF.main(args + [os.path.join(tmp, "ref.json")]), 0)
            with open(os.path.join(tmp, "ref.json"), "rb") as f:
                ref = f.read()
            for suffix in (".new", ".partial"):      # a job's weights or the greedy's state; the plan file's
                out, said = os.path.join(tmp, "PLAN%s.json" % suffix), io.StringIO()
                with mock.patch.object(PL, "WEIGHT_JOB", 5), mock.patch.object(PL, "EVERY_S", 0.0):
                    with mock.patch("sys.stdout", said), mock.patch("sys.stderr", new_callable=io.StringIO):
                        with fulldisk.full(suffix):
                            self.assertEqual(PF.main(args + [out, "--nproc", "2"]), 2)
                lines = said.getvalue().splitlines()
                self.assertEqual(lines[-2].split()[:3], ["PLANFILE", "FAILED", "DISK-FULL"], lines)
                self.assertRegex(lines[-1], r"^STEP planfile END rc=2 done=\d+ total=\d+ wall=\d+$")
                left = [os.path.join(r, f) for r, _, fs in os.walk(tmp) for f in fs if f.endswith((".new", ".partial"))]
                self.assertEqual(left, [])
                with mock.patch("sys.stdout", new_callable=io.StringIO), mock.patch("sys.stderr", new_callable=io.StringIO):
                    self.assertEqual(PF.main(args + [out, "--nproc", "2"]), 0)
                with open(out, "rb") as f:
                    self.assertEqual(f.read(), ref)


class Dying(W.Workers):
    """the weight pass's workers, every one killed before its first job (the memory killer's way)."""

    def run(self, jobs):
        for p in self.procs:
            os.kill(p.pid, signal.SIGKILL)
        yield from super().run(jobs)


class FailedWord(unittest.TestCase):
    def test_a_job_s_own_error_and_a_dead_worker_are_named_with_the_jobs_the_record_keeps(self):
        with tempfile.TemporaryDirectory() as tmp:
            st_dir, rec_dir = station_files(tmp)
            out = os.path.join(tmp, "PLAN.json")
            args, keys0, made = ["--stations", st_dir, "--record", rec_dir, "--out", out], PL._keys, []

            def keys(job):
                made.append(job)
                if len(made) > 1:
                    raise Stop("a job's own error")
                return keys0(job)
            said = io.StringIO()
            with mock.patch.object(PL, "WEIGHT_JOB", 1), mock.patch.object(PL, "EVERY_S", 0.0), \
                    mock.patch("sys.stdout", said), mock.patch("sys.stderr", new_callable=io.StringIO):
                with mock.patch.object(PL, "_keys", keys), self.assertRaises(Stop):
                    PF.main(args)
                with mock.patch.object(PL, "Workers", Dying), mock.patch.object(W, "WATCH_S", 0.2):
                    self.assertEqual(PF.main(args + ["--nproc", "2"]), 1)
                lines = said.getvalue().splitlines()
                self.assertRegex(lines[-4], r"^PLANFILE FAILED Stop \(a job's own error\) phase=weights done=1 of \d+ kept$")
                self.assertRegex(lines[-3], r"^STEP planfile END rc=1 done=1 total=\d+ wall=\d+$")
                self.assertRegex(lines[-2], r"^PLANFILE FAILED WORKER-DIED \(WORKER-DIED: .*\) phase=weights done=1 of \d+ kept$")
                self.assertRegex(lines[-1], r"^STEP planfile END rc=1 done=1 total=\d+ wall=\d+$")
                self.assertEqual(PF.main(args), 0)


def greedy_instance(n=80, seed=3):
    """a lazy greedy's inputs: random weights, each problem's ball 1 to 8 random others, keys = the closed balls' weights."""
    rng = np.random.default_rng(seed)
    w = rng.integers(1, 50, n).astype(np.int64)
    nbr = [np.unique(rng.integers(0, n, 8)) for _ in range(n)]
    return w, ["%04d" % i for i in range(n)], nbr, np.array([int(w[i] + w[nbr[i]].sum()) for i in range(n)], np.int64)


def greedy_of(inst, ball, cache, resume=None):
    w, sha, _, keys = inst
    served, rep_of = np.zeros(len(w), bool), np.full(len(w), -1, np.int64)
    reps, st = PL.lazy_greedy(w, sha, ball, keys, served, rep_of, np.ones(len(w), bool), cache=cache, resume=resume)
    return list(reps), dict(st), rep_of.tolist()


class GreedyCache(unittest.TestCase):
    def test_a_stop_while_the_ball_cache_evicts_then_a_restart_gives_the_unstopped_choices_and_stats(self):
        inst = greedy_instance()
        want = greedy_of(inst, lambda i: inst[2][i], 3)    # a cache of 3 balls: it evicts all along the greedy
        balls = want[1]["balls"]
        self.assertGreater(balls, len(inst[0]))            # balls made again after their eviction
        with tempfile.TemporaryDirectory() as tmp:
            for after in (7, balls // 2, balls - 5):
                st = {"calls": 0, "stop": True}

                def ball(i):
                    st["calls"] += 1
                    if st["stop"] and st["calls"] > after:
                        raise Stop("greedy")
                    return inst[2][i]
                d = os.path.join(tmp, "after-%d" % after)
                with self.subTest(after=after), mock.patch.object(PL, "EVERY_S", 0.0):
                    with self.assertRaises(Stop):
                        greedy_of(inst, ball, 3, PL.ResumeRecord(d, {"after": after}))
                    self.assertTrue(os.path.isfile(os.path.join(d, "greedy.npz")))
                    st["stop"] = False
                    self.assertEqual(greedy_of(inst, ball, 3, PL.ResumeRecord(d, {"after": after})), want)


class NoScratchStoreLeft(unittest.TestCase):
    def test_a_stop_as_the_weight_pass_s_workers_start_leaves_no_scratch_store(self):
        with tempfile.TemporaryDirectory() as t, mock.patch.object(tempfile, "tempdir", t), \
                mock.patch.object(PL, "write_store", lambda d, *a: os.makedirs(d, exist_ok=True) or d), \
                mock.patch.object(PL, "Workers", side_effect=stepend.Stopped(stepend.SIGTERM_RC)):
            with self.assertRaises(stepend.Stopped):
                PL.weight_pass(None, np.ones(5, np.int64), np.zeros(5, bool), 1.0, nproc=2)
            self.assertEqual(os.listdir(t), [])


class WholeBesideRecord(unittest.TestCase):
    def test_a_stop_after_the_rename_is_ignored_and_a_restart_beside_the_record_ends_0(self):
        real = PL.remove_record

        def ended_here(path):   # a SIGTERM as the record is to be removed, which is left as a SIGKILL leaves it
            if path != out + PF.RESUME_SUFFIX:
                return real(path)
            os.kill(os.getpid(), signal.SIGTERM)
        with tempfile.TemporaryDirectory() as tmp:
            st_dir, rec_dir = station_files(tmp)
            args, out = ["--stations", st_dir, "--record", rec_dir, "--out"], os.path.join(tmp, "PLAN.json")
            said = io.StringIO()
            with mock.patch("sys.stdout", said), mock.patch("sys.stderr", new_callable=io.StringIO):
                with mock.patch.object(PL, "remove_record", ended_here):
                    self.assertEqual(PF.main(args + [out]), 0)   # the stop after the file's rename is ignored
                self.assertTrue(os.path.isfile(os.path.join(out + PF.RESUME_SUFFIX, "binding.json")))
                ref = open(out, "rb").read()
                self.assertEqual(PF.main(args + [out]), 0)   # the restart: the file whole, untouched; its record removed
                self.assertFalse(os.path.exists(out + PF.RESUME_SUFFIX))
                os.makedirs(out + PF.RESUME_SUFFIX)   # a record of other inputs beside the file: refused, kept
                with open(os.path.join(out + PF.RESUME_SUFFIX, "binding.json"), "w") as f:
                    f.write("{}")
                self.assertEqual(PF.main(args + [out]), 2)
            lines, n = said.getvalue().splitlines(), json.loads(ref)["record"]["members"]
            self.assertEqual(open(out, "rb").read(), ref)
            self.assertTrue(os.path.isfile(os.path.join(out + PF.RESUME_SUFFIX, "binding.json")))
            self.assertEqual([x.split()[:3] for x in lines if x.startswith("PLANFILE ")],
                             [["PLANFILE", "OK", out]] * 2 + [["PLANFILE", "REFUSED-INPUT", "(OUT:"]])
            self.assertRegex(lines[3], r"^STEP planfile END rc=0 done=\d+ total=%d wall=\d+$" % n)
