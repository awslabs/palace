# Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
# SPDX-License-Identifier: Apache-2.0
"""THE SAMPLES STEP RESUMABLE AND PARALLEL (devcut.samples: make's units, its ResumeRecord, run_units, next_fits and forced_pass):
on a synthetic plan with the cut and the forced builds stood in (each a function of its model alone, made in a random
time so that workers finish in another order every run), the file is the same at 1, 2 and 3 workers, after a process
group killed at a random point and started again (three kills, then the end), and only the units the record lacks are
made again; a record of another binding is refused by name; an error is the one today's serial order meets first."""
import json
import os
import random
import signal
import tempfile
import time
import unittest
from multiprocessing import get_context
from unittest import mock

import numpy as np

from devcut import samples
from keys import stepend
from keys.tests import fulldisk
from keys.workers import WorkerDied
from devcut.tests.test_samples import device, plan_dir

KINDS = ("window-plain", "corner-compound", "corner-fillet", "window-plain", "corner-single-vertex")


def cut_standin(dev, P, tmp, name):
    """a model's cut facts from its name alone: a class by rank, a gap of many digits (the record's JSON form round trips)."""
    k = int(name[1:])
    time.sleep(random.random() * 0.004)
    return {"cut": "OK" if k % 11 else "UNION", "class": k % 3 == 0, "gap_um": None if k % 5 == 0 else 0.1 + k / 7.0}


def fit_standin(dev, P, tmp, name, count, table):
    """a model's check_fit pair from its rank alone: legs that cannot run (a chain of candidates), refused builds, fits."""
    k = int(name[1:])
    time.sleep(random.random() * 0.004)
    return ({"thick-order5": "SIZE"}, None) if k % 4 in (0, 1) else ({}, "BUILD:NO-MESH r%05d" % k) if k % 7 == 2 else ({}, None)


def patches(cut=cut_standin, fit=fit_standin, every=None):
    ps = [mock.patch.object(samples.localdev, "Device", lambda p: p),
          mock.patch("devcut.build_library.read_problem", lambda p: {"page_kind": samples.entry.load(p)["kind"]}),
          mock.patch.object(samples, "cut_facts", cut), mock.patch.object(samples, "check_fit", fit)]
    return ps + ([mock.patch.object(samples, "RESUME_EVERY_S", every)] if every is not None else [])


def run(D, dev, workers, **kw):
    """samples.make under the stand-ins; returns the file's bytes."""
    ps = patches(**kw)
    for p in ps:
        p.start()
    try:
        with open(os.devnull, "w") as quiet:
            samples.make(D, [(None, dev)], "MUMPS", workers=workers, progress=samples.Progress(quiet))
    finally:
        for p in ps:
            p.stop()
    with open(os.path.join(D, samples.SAMPLES_FILE), "rb") as f:
        return f.read()


def killed_child(D, dev, workers):
    """the step in a process group of its own (os.setsid), its record written after every unit, slowed down."""
    os.setsid()

    def slow(*a):
        time.sleep(0.03)
        return cut_standin(*a)
    try:
        run(D, dev, workers, cut=slow, every=0.0)
    finally:
        os._exit(0)


class Resumable(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory()
        self.dev = device(os.path.join(self.tmp.name, "d.npz"), "a" * 64)
        self.n = 0

    def tearDown(self):
        self.tmp.cleanup()

    def plan(self, n=60):
        self.n += 1
        return plan_dir(os.path.join(self.tmp.name, "p%d" % self.n), [KINDS[k % len(KINDS)] for k in range(n)])

    def test_the_file_is_the_same_at_one_two_and_three_workers(self):
        ref = run(self.plan(), self.dev, 1)
        s = json.loads(ref)
        self.assertTrue(any(m.get("check_pass", {}).get("word") == "REPLACES" for m in s["models"]))   # a chain was walked
        for w in (2, 3, 3):
            D = self.plan()
            self.assertEqual(run(D, self.dev, w), ref, "workers %d" % w)
            self.assertFalse(os.path.exists(os.path.join(D, samples.SAMPLES_FILE + samples.RESUME_SUFFIX)))

    def test_three_kills_at_random_points_then_the_end_give_the_same_file(self):
        ref, D = run(self.plan(90), self.dev, 1), self.plan(90)
        rec = os.path.join(D, samples.SAMPLES_FILE + samples.RESUME_SUFFIX)
        seen = []
        for kill in range(3):
            p = get_context("fork").Process(target=killed_child, args=(D, self.dev, 1 + kill % 3))
            p.start()
            time.sleep(0.1 + 0.2 * random.random())   # at most 10 + 20 + 30 of the 90 units
            os.killpg(p.pid, signal.SIGKILL)
            p.join()
            self.assertFalse(os.path.exists(os.path.join(D, samples.SAMPLES_FILE)), "kill %d came after the end" % kill)
            seen.append(len(samples.entry.load(rec)["cut"]) if os.path.exists(rec) else 0)
        self.assertGreater(max(seen), 0)
        self.assertEqual(seen, sorted(seen))                    # a restart keeps what its record holds
        self.assertEqual(run(D, self.dev, 2), ref)
        self.assertEqual(sorted(os.listdir(D)), ["build-list.tsv", "problems", "rows", samples.SAMPLES_FILE])  # nothing else

    def test_a_worker_s_death_ends_the_step_by_name_its_units_kept_and_a_restart_gives_the_same_file(self):
        ref, D, first = run(self.plan(30), self.dev, 1), self.plan(30), [True]

        def cut(dev, P, tmp, name):
            if name == "r00013" and first[0]:
                os.kill(os.getpid(), signal.SIGKILL)       # the memory killer's way: no word, no exit code of its own
            return cut_standin(dev, P, tmp, name)
        with mock.patch("keys.workers.WATCH_S", 0.2), self.assertRaises(WorkerDied):
            run(D, self.dev, 2, cut=cut)
        kept = samples.entry.load(os.path.join(D, samples.SAMPLES_FILE + samples.RESUME_SUFFIX))["cut"]
        self.assertNotIn("13", kept)
        first[0] = False
        self.assertEqual(run(D, self.dev, 3, cut=cut), ref)

    def test_a_restart_makes_only_the_units_its_record_lacks(self):
        D, made, first = self.plan(30), [], [True]

        def cut(dev, P, tmp, name):
            made.append(name)
            if name == "r00017" and first[0]:
                raise samples.Refused("STOP: a refusal that ends the first call")
            return cut_standin(dev, P, tmp, name)
        with self.assertRaises(samples.Refused):
            run(D, self.dev, 1, cut=cut)
        self.assertEqual(len(made), 30)
        made.clear()
        ref, first[0] = run(self.plan(30), self.dev, 1), False
        made.clear()
        self.assertEqual(run(D, self.dev, 1, cut=cut), ref)
        self.assertEqual(made, ["r00017"])

    def test_a_record_of_another_binding_is_refused_by_name(self):
        D = self.plan(12)

        def cut(dev, P, tmp, name):
            if name == "r00009":
                raise samples.Refused("STOP: the first call ends")
            return cut_standin(dev, P, tmp, name)
        with self.assertRaises(samples.Refused):
            run(D, self.dev, 1, cut=cut)
        with open(os.path.join(D, "problems", "%064x.problem.json" % 3), "w") as f:
            json.dump({"kind": "window-plain", "device": {"mesh_sha256": "a" * 64}, "moved": 1}, f)
        with self.assertRaises(samples.Refused) as x:
            run(D, self.dev, 1)
        self.assertTrue(str(x.exception).startswith("SAMPLES-RESUME"), str(x.exception))

    def test_a_record_of_another_mesher_or_of_a_re_saved_device_is_refused_by_name(self):
        code, jl = os.path.join(self.tmp.name, "devcut"), os.path.join(self.tmp.name, "window_validation")
        for d, files in ((code, ("samples.py", "mesher.jl")), (jl, ("PolygonWindowMesh.jl", "Manifest.toml"))):
            os.makedirs(d)
            for f in files:
                with open(os.path.join(d, f), "w") as g:
                    g.write("one")

        def cut(dev, P, tmp, name):
            if name == "r00009":
                raise samples.Refused("STOP: the first call ends")
            return cut_standin(dev, P, tmp, name)
        for changed in (None, os.path.join(code, "mesher.jl"), os.path.join(jl, "PolygonWindowMesh.jl"),
                        os.path.join(jl, "Manifest.toml"), self.dev):
            D = self.plan(12)
            with self.subTest(changed=changed), mock.patch.object(samples, "__file__", os.path.join(code, "samples.py")), \
                    mock.patch.object(samples.mesh, "WINDOW_MESHER", jl):
                with self.assertRaises(samples.Refused):
                    run(D, self.dev, 1, cut=cut)              # the record of the first call kept
                if changed == self.dev:                       # the same mesh's device, saved again with more in it
                    np.savez(self.dev, spec_json=np.array(json.dumps({"mesh_sha256": "a" * 64})), more=np.zeros(1))
                elif changed is not None:
                    with open(changed, "a") as g:
                        g.write("two")
                if changed is None:
                    self.assertEqual(json.loads(run(D, self.dev, 1))["plan"]["models"], 12)
                    continue
                with self.assertRaises(samples.Refused) as x:
                    run(D, self.dev, 1)
                self.assertTrue(str(x.exception).startswith("SAMPLES-RESUME"), str(x.exception))

    def test_the_error_word_is_the_lowest_rank_s_at_any_worker_count(self):
        def cut(dev, P, tmp, name):
            if name in ("r00007", "r00023"):
                raise samples.Refused("CUTWORD: %s" % name)
            return cut_standin(dev, P, tmp, name)
        for w in (1, 3):
            with self.subTest(workers=w), self.assertRaises(samples.Refused) as x:
                run(self.plan(30), self.dev, w, cut=cut)
            self.assertEqual(str(x.exception), "CUTWORD: r00007")

    def test_the_last_line_is_the_end_line(self):
        D, out = self.plan(10), []
        ps = patches()
        for p in ps:
            p.start()
        try:
            with mock.patch("builtins.print", lambda *a, **k: out.append(" ".join(map(str, a)))):
                rc = samples.main(["--plan-dir", D, "--device", self.dev, "--workers", "2"])
        finally:
            for p in ps:
                p.stop()
        self.assertEqual(rc, 0)
        self.assertTrue(out[-2].startswith("SAMPLES OK "), out)
        self.assertRegex(out[-1], r"^STEP samples END rc=0 done=10 total=10 wall=\d+$")

    def test_a_refused_step_ends_rc_2_with_the_models_cut_and_its_resume_record_kept(self):
        D, out = self.plan(10), []

        def cut(dev, P, tmp, name):
            if name == "r00004":
                raise samples.Refused("CUTWORD: r00004")
            return cut_standin(dev, P, tmp, name)
        ps = patches(cut=cut)
        for p in ps:
            p.start()
        try:
            with mock.patch("builtins.print", lambda *a, **k: out.append(" ".join(map(str, a)))):
                rc = samples.main(["--plan-dir", D, "--device", self.dev])
        finally:
            for p in ps:
                p.stop()
        self.assertEqual(rc, 2)
        self.assertTrue(out[-2].startswith("SAMPLES REFUSED %s CUTWORD: r00004" % D), out)
        self.assertRegex(out[-1], r"^STEP samples END rc=2 done=9 total=10 wall=\d+$")
        self.assertEqual(sorted(os.listdir(D)), ["build-list.tsv", "problems", "rows", samples.SAMPLES_FILE + samples.RESUME_SUFFIX])


class ForcedPass(unittest.TestCase):
    def test_the_forced_pass_is_today_s_pass_forced_on_random_plans_with_errors(self):
        """today's serial reading (the cut of every row, draw, pass_forced with check_fit read in its own order) against
        make at 1 and 3 workers: the same models, or the same error word (the first FIT today's order meets that raises)."""
        for seed in range(8):
            rnd = random.Random(seed)
            kinds = [rnd.choice(KINDS[:3]) for _ in range(40)]
            word = {k: rnd.choice(["fit"] * 5 + ["unfit"] * 5 + ["error"]) for k in range(40)}

            def fit(dev, P, tmp, name, count, table):
                w = word[int(name[1:])]
                if w == "error":
                    raise samples.Refused("FAULT: %s's build at the samples step" % name)
                return ({"thick-order5": "SIZE"}, None) if w == "unfit" else ({}, None)
            today = samples.draw([dict(rank=k, name="r%05d" % k, kind=kinds[k], label=None, **cut_standin(None, None, None,
                                                                                                       "r%05d" % k))
                                  for k in range(40)])
            try:
                want = samples.pass_forced(today, lambda m: fit(None, None, None, m["name"], m["count"], None))
            except samples.Refused as x:
                want = str(x)
            for w in (1, 3):
                with tempfile.TemporaryDirectory() as t, self.subTest(seed=seed, workers=w):
                    D = plan_dir(os.path.join(t, "p"), kinds)
                    dev = device(os.path.join(t, "d.npz"), "a" * 64)
                    try:
                        got = json.loads(run(D, dev, w, fit=fit))["models"]
                    except samples.Refused as x:
                        got = str(x)
                    self.assertEqual(got, json.loads(json.dumps(want)))


class FullDisk(unittest.TestCase):
    def test_a_full_disk_is_disk_full_rc_2_no_temporary_file_left_and_the_next_call_ends_the_file(self):
        with tempfile.TemporaryDirectory() as t:
            dev = device(os.path.join(t, "d.npz"), "a" * 64)
            ref = run(plan_dir(os.path.join(t, "ref"), [KINDS[k % len(KINDS)] for k in range(12)]), dev, 1)
            for suffix in (".new", ".partial"):     # the resume record's write; the samples file's
                D, out = plan_dir(os.path.join(t, "p" + suffix), [KINDS[k % len(KINDS)] for k in range(12)]), []
                ps = patches(every=0.0)
                for p in ps:
                    p.start()
                try:
                    with mock.patch("builtins.print", lambda *a, **k: out.append(" ".join(map(str, a)))):
                        with fulldisk.full(suffix):
                            rc = samples.main(["--plan-dir", D, "--device", dev, "--workers", "2"])
                finally:
                    for p in ps:
                        p.stop()
                self.assertEqual((rc, out[-2].split()[:3]), (2, ["SAMPLES", "FAILED", "DISK-FULL"]), out)
                self.assertRegex(out[-1], r"^STEP samples END rc=2 done=\d+ total=12 wall=\d+$")
                self.assertEqual([f for f in os.listdir(D) if f.endswith((".new", ".partial"))], [])
                self.assertEqual(run(D, dev, 2), ref)


class FailedWord(unittest.TestCase):
    def command(self, D, dev, cut, out):
        ps = patches(cut=cut, every=0.0)
        for p in ps:
            p.start()
        try:
            with mock.patch("builtins.print", lambda *a, **k: out.append(" ".join(map(str, a)))):
                return samples.main(["--plan-dir", D, "--device", dev, "--workers", "2"])
        finally:
            for p in ps:
                p.stop()

    def test_a_dead_worker_and_a_unit_s_own_error_are_named_with_the_models_cut_its_record_keeps(self):
        with tempfile.TemporaryDirectory() as t:
            dev = device(os.path.join(t, "d.npz"), "a" * 64)
            for what in ("WORKER-DIED", "RuntimeError"):
                D, out = plan_dir(os.path.join(t, what), [KINDS[k % len(KINDS)] for k in range(10)]), []

                def cut(dev, P, tmp, name):
                    if name == "r00006":
                        time.sleep(0.5)                 # the units before it recorded first
                        if what == "WORKER-DIED":
                            os.kill(os.getpid(), signal.SIGKILL)
                        raise RuntimeError("a unit's own error")
                    return cut_standin(dev, P, tmp, name)
                with self.subTest(what=what), mock.patch("keys.workers.WATCH_S", 0.2):
                    if what == "RuntimeError":
                        with self.assertRaises(RuntimeError):
                            self.command(D, dev, cut, out)
                    else:
                        self.assertEqual(self.command(D, dev, cut, out), 1)
                    kept = len(samples.entry.load(os.path.join(D, samples.SAMPLES_FILE + samples.RESUME_SUFFIX))["cut"])
                    self.assertGreater(kept, 0)
                    self.assertTrue(out[-2].startswith("SAMPLES FAILED %s %s cut=%d of 10 kept (" % (what, D, kept)), out)
                    self.assertRegex(out[-1], r"^STEP samples END rc=1 done=%d total=10 wall=\d+$" % kept)


class ProgressLine(unittest.TestCase):
    def test_the_cuts_expected_end_and_the_forced_pass_s_end_of_the_fits_known_so_far(self):
        import io
        out = io.StringIO()
        p = samples.Progress(out)
        for phase in ("cut", "fit"):
            p.begin(phase, 2, 10)
            p.made, p.t0 = 3, time.time() - 60.0
            p.line()
        cut, fit = out.getvalue().splitlines()
        self.assertRegex(cut, r"^SAMPLES PROGRESS cut done=2 of 10 made=3 rate=3\.00/min eta=\d{4}-\d\d-\d\dT\d\d:\d\d:\d\dZ$")
        self.assertRegex(fit, r"^SAMPLES PROGRESS fit done=2 of 10 made=3 rate=3\.00/min eta_known=\d{4}-\d\d-\d\dT")


class RefusedFit(unittest.TestCase):
    def test_a_refused_fit_ends_its_own_kind_s_chain_the_others_go_on_and_are_kept(self):
        with tempfile.TemporaryDirectory() as t:
            dev = device(os.path.join(t, "d.npz"), "a" * 64)
            D = plan_dir(os.path.join(t, "p"), [KINDS[k % len(KINDS)] for k in range(30)])

            def fit(dev, P, tmp, name, count, table):
                if name == "r00000":                        # the first model: its kind's forced one
                    raise samples.Refused("FITWORD: r00000")
                return fit_standin(dev, P, tmp, name, count, table)
            with self.assertRaises(samples.Refused) as x:
                run(D, dev, 2, fit=fit)
            self.assertEqual(str(x.exception), "FITWORD: r00000")
            made = samples.entry.load(os.path.join(D, samples.SAMPLES_FILE + samples.RESUME_SUFFIX))["fit"]
            kinds = {KINDS[int(r) % len(KINDS)] for r in made}
            self.assertNotIn("0", made)                     # the refused FIT is not kept
            self.assertGreaterEqual(len(kinds), 2, made)    # the other kinds' chains were made and kept


class NoScratchLeft(unittest.TestCase):
    def test_a_stop_as_the_workers_start_or_as_they_are_closed_leaves_no_scratch_folder(self):
        real_close = samples.Workers.close

        def close_then_stop(pool):   # a stop that lands in the finally once the workers are closed
            real_close(pool)
            raise stepend.Stopped(stepend.SIGTERM_RC)
        with tempfile.TemporaryDirectory() as t:
            dev, scratch = device(os.path.join(t, "d.npz"), "a" * 64), os.path.join(t, "scratch")
            os.mkdir(scratch)
            for where, p in (("start", mock.patch.object(samples, "Workers", side_effect=stepend.Stopped(143))),
                             ("close", mock.patch.object(samples.Workers, "close", close_then_stop))):
                with self.subTest(where=where):
                    D, ps = plan_dir(os.path.join(t, where), [KINDS[k % len(KINDS)] for k in range(6)]), patches() + [p]
                    for q in ps:
                        q.start()
                    try:
                        with open(os.devnull, "w") as quiet, self.assertRaises(stepend.Stopped):
                            samples.make(D, [(None, dev)], "MUMPS", scratch, workers=2, progress=samples.Progress(quiet))
                    finally:
                        for q in ps:
                            q.stop()
                    self.assertEqual(os.listdir(scratch), [])


    def test_a_stop_as_the_scratch_folder_is_removed_is_ignored_the_folder_removed_and_the_file_written(self):
        real = samples.shutil.rmtree

        def stop_then_remove(path, *a, **k):   # a SIGTERM as make's cleanup removes its scratch (the units all made)
            os.path.basename(path).startswith("samples-") and os.kill(os.getpid(), signal.SIGTERM)
            return real(path, *a, **k)
        with tempfile.TemporaryDirectory() as t:
            dev, scratch = device(os.path.join(t, "d.npz"), "a" * 64), os.path.join(t, "scratch")
            os.mkdir(scratch)
            D, ps = plan_dir(os.path.join(t, "p"), list(KINDS)), patches()
            before = stepend.stop_on_signals()
            for q in ps:
                q.start()
            try:
                with open(os.devnull, "w") as quiet, mock.patch.object(samples.shutil, "rmtree", stop_then_remove):
                    samples.make(D, [(None, dev)], "MUMPS", scratch, workers=2, progress=samples.Progress(quiet))
            finally:
                for q in ps:
                    q.stop()
                stepend.restore_signals(before)
            self.assertEqual(os.listdir(scratch), [])
            self.assertTrue(os.path.isfile(os.path.join(D, samples.SAMPLES_FILE)))

class WholeBesideRecord(unittest.TestCase):
    def test_a_stop_after_the_rename_is_ignored_and_a_restart_beside_the_record_ends_with_the_same_file(self):
        def ended_here(record):   # a SIGTERM as the record is to be removed, which is left as a SIGKILL there leaves it
            os.kill(os.getpid(), signal.SIGTERM)
        with tempfile.TemporaryDirectory() as t:
            dev, D = device(os.path.join(t, "d.npz"), "a" * 64), plan_dir(os.path.join(t, "p"), list(KINDS) * 4)
            rec = os.path.join(D, samples.SAMPLES_FILE + samples.RESUME_SUFFIX)
            before = stepend.stop_on_signals()
            try:
                with mock.patch.object(samples.ResumeRecord, "remove", ended_here):
                    ref = run(D, dev, 1, every=0.0)   # make ends: the stop after the file's rename is ignored
            finally:
                stepend.restore_signals(before)
            self.assertTrue(os.path.isfile(rec))
            self.assertEqual(run(D, dev, 2), ref)   # the restart: the file whole, untouched; its record removed
            self.assertFalse(os.path.exists(rec))
            with open(rec, "w") as f:   # a record of other inputs beside the file: refused, kept
                json.dump({"resume_version": samples.RESUME_VERSION, "binding": {}, "cut": {}, "fit": {}}, f)
            with self.assertRaises(samples.Refused) as x:
                run(D, dev, 1)
            self.assertTrue(str(x.exception).startswith("SAMPLES-EXISTS") and os.path.isfile(rec), str(x.exception))
            h = signal.getsignal(signal.SIGTERM)
            run(plan_dir(os.path.join(t, "q"), list(KINDS)), dev, 1)
            self.assertIs(signal.getsignal(signal.SIGTERM), h)   # make alone (no step's handler set) holds no stop

