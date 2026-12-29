# Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
# SPDX-License-Identifier: Apache-2.0
"""THE SEED WAY AT THE JOIN (devcut.mesh.join): the model's decided way is ONE fresh child, the front's
or the seed way's (the first way at Gmsh's RandomSeed N, the token join.SEED_FLAG=N); where that child dies by SIGSEGV inside
the cavity's mesher (it left the cavity mark) AND a seed is left, SeedDecided names the next seed; no seed left, a death
without the mark, a failed check or any other end: JOIN-FAULT as the front's, never another seed. Each child is a real
process (test_join_signal's stand-in), scripted call by call."""
import os
import subprocess
import sys
import tempfile
import unittest
from unittest import mock

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__)))))
from devcut import join, mesh  # noqa: E402
from devcut.tests.test_join_signal import CHILD, GMSH  # noqa: E402


def run_join(acts, front=False, seed=None, next_seeds=()):
    """devcut.mesh.join at the tag base, its children the stand-in doing ACTS[i] at call i: (the record or the SeedDecided
    raised, every child's command line)."""
    calls, real = [], subprocess.run

    def run(args, **kw):
        calls.append(list(args))
        return real([sys.executable, "-c", CHILD, args[5], args[6], acts[len(calls) - 1]], **kw)
    with tempfile.TemporaryDirectory() as d, mock.patch.object(mesh.subprocess, "run", side_effect=run):
        try:
            rec = mesh.join(d, "base", GMSH, 1.9, front=front, seed=seed, next_seeds=next_seeds)
        except mesh.SeedDecided as e:
            rec = e
        return rec, calls


class TestSeedWay(unittest.TestCase):
    def test_the_seeds_are_the_next_two_after_gmshs_default_in_that_order(self):
        self.assertEqual(mesh.SEED_WAY_SEEDS, (2, 3))

    def test_todays_ways_are_stamped_with_no_seed(self):
        for front, way in ((False, "first"), (True, "front")):
            with self.subTest(way=way):
                rec, calls = run_join(["ok"], front=front)
                self.assertEqual((rec["ok"], rec["join_way"], rec["join_seed"], "seed_way_rc" in rec), (True, way, None, False))
                self.assertFalse(any(a.startswith(join.SEED_FLAG) for a in calls[0]))

    def test_a_marked_crash_of_the_front_with_a_seed_left_decides_the_next_seed(self):
        rec, calls = run_join(["segv"], front=True, next_seeds=(2, 3))
        self.assertIsInstance(rec, mesh.SeedDecided)
        self.assertEqual((rec.next_seed, rec.decision, len(calls), calls[0][-1]),
                         (2, {"tag": "base", "join_way": "front", "join_seed": None, "rc": -11, "cavity_mark": True}, 1,
                          join.FRONT_FLAG))

    def test_a_marked_crash_at_seed_two_decides_seed_three(self):
        rec, calls = run_join(["segv"], front=True, seed=2, next_seeds=(3,))
        self.assertIsInstance(rec, mesh.SeedDecided)
        self.assertEqual((rec.next_seed, rec.decision["join_way"], rec.decision["join_seed"], len(calls)), (3, "first-seed", 2, 1))
        self.assertEqual(calls[0][-1], join.SEED_FLAG + "=2")   # the seed way's one child: the first way at the seed,
        self.assertNotIn(join.FRONT_FLAG, calls[0])             # never the front's token

    def test_with_no_seed_left_a_marked_crash_is_join_fault_as_before(self):
        for front, seed, way in ((True, None, "front"), (True, 3, "first-seed")):
            with self.subTest(way=way, seed=seed):
                rec, calls = run_join(["segv"], front=front, seed=seed)
                self.assertEqual((rec["ok"], rec["word"], rec["join_way"], rec["join_seed"], len(calls)),
                                 (False, "JOIN-FAULT", way, seed, 1))
                self.assertEqual(rec.get("seed_way_rc"), None if seed is None else [-11])

    def test_a_crash_without_the_mark_or_any_other_death_is_join_fault_never_a_seed(self):
        for act in ("segvoff", "segvafter", "abrt", "kill", "exit137", "norecord"):
            for seed in (None, 2):
                with self.subTest(act=act, seed=seed):
                    rec, calls = run_join([act], front=True, seed=seed, next_seeds=(3,) if seed else (2, 3))
                    self.assertEqual((rec["ok"], rec["word"], len(calls)), (False, "JOIN-FAULT", 1))

    def test_a_failed_check_is_never_retried_with_another_seed(self):
        """a join that fails its checks in the front or at a seed ends JOIN-FAULT (a refusal after a SIGSEGV is
        never a stored JOIN), with seeds left: no SeedDecided, no second child."""
        for seed in (None, 2):
            with self.subTest(seed=seed):
                rec, calls = run_join(["check"], front=True, seed=seed, next_seeds=(3,) if seed else (2, 3))
                self.assertEqual((rec["ok"], rec["word"], len(calls)), (False, "JOIN-FAULT", 1))

    def test_a_seed_ways_clean_child_is_the_models_join_stamped_with_its_seed(self):
        rec, calls = run_join(["ok"], front=True, seed=2, next_seeds=(3,))
        self.assertEqual((rec["ok"], "word" in rec, rec["join_way"], rec["join_seed"], rec["seed_way_rc"], rec["first_way_rc"],
                          len(calls)), (True, False, "first-seed", 2, [0], [], 1))


if __name__ == "__main__":
    unittest.main()
