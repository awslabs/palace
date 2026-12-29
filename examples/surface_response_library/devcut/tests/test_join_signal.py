# Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
# SPDX-License-Identifier: Apache-2.0
"""THE JOIN'S SIGNALS (rulings P10BC-R181, R185; devcut.mesh.join): a join child that dies by SIGSEGV runs once more in a
fresh process; two SIGSEGV deaths that BOTH left the cavity mark (join.CAVITY_MARK: the cavity's mesher crashed) raise
FrontDecided (the model's every join by the front, decided by devcut.build); two SIGSEGV of which one left no mark, every
other end of the repeat and every other death are JOIN-FAULT; one SIGSEGV then a clean first way is the first way's join;
the model's front (front=True) is one child by the front from the start; before every child the record, the joined mesh
and the mark of an earlier child are removed. Each child is a real process (a stand-in), scripted call by call."""
import os
import subprocess
import sys
import tempfile
import unittest
from unittest import mock

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__)))))
from devcut import build, join, mesh  # noqa: E402

CHILD = r'''
import json, os, signal, sys
d, tag, act = sys.argv[1:4]
def rec(ok):
    json.dump({"ok": ok, "error": None if ok else "JoinError('tetrahedra cross z_m = 1')", "record": {"z_m": 2.4}},
              open(os.path.join(d, "join-%s.json" % tag), "w"))
if act == "segvafter":   # its record and mesh written, then a death off the cavity's mesher (the check's ending E17)
    rec(True); open(os.path.join(d, "thick-%s.msh2" % tag), "w").close()
if act == "segv":        # a death inside the cavity's volume mesh generation: the mark left
    open(os.path.join(d, MARK % tag), "w").close()
if act in ("segv", "segvoff", "segvafter", "abrt", "kill"):
    os.kill(os.getpid(), {"abrt": signal.SIGABRT, "kill": signal.SIGKILL}.get(act, signal.SIGSEGV))
if act == "exit137":
    os._exit(137)
if act in ("ok", "check"):
    rec(act == "ok")
'''.replace("MARK", repr(join.CAVITY_MARK))
GMSH = {"GMSH_LIB": "/pinned/gmsh/lib", "GMSH_LIBPATH": ""}


def run_join(acts, front=False, stale=False):
    """devcut.mesh.join at the tag base with a wall bound, its children the stand-in doing ACTS[i] at call i (STALE: an
    earlier attempt's ok record, joined mesh and manifest in the folder first): the join's record (or the FrontDecided
    raised), every child's command line as mesh.join_child built it, the folder's files at the end."""
    calls, real = [], subprocess.run

    def run(args, **kw):
        calls.append(list(args))
        return real([sys.executable, "-c", CHILD, args[5], args[6], acts[len(calls) - 1]], **kw)
    with tempfile.TemporaryDirectory() as d, mock.patch.object(mesh.subprocess, "run", side_effect=run):
        for f in ("join-base.json", "thick-base.msh2", "thick-base.json") if stale else ():
            with open(os.path.join(d, f), "w") as h:
                h.write('{"ok": true, "error": null, "record": {}}' if f == "join-base.json" else "stale")
        try:
            rec = mesh.join(d, "base", GMSH, 1.9, front=front)
        except mesh.FrontDecided as e:
            rec = e
        return rec, calls, sorted(os.listdir(d))


class TestSignals(unittest.TestCase):
    def test_a_clean_first_way_runs_once_and_is_stamped_first(self):
        rec, calls, _ = run_join(["ok"])
        self.assertEqual((rec["ok"], "word" in rec, rec["join_way"], rec["first_way_rc"], rec["first_way_cavity_mark"],
                          len(calls)), (True, False, "first", [0], [False], 1))
        self.assertEqual(calls[0][4:], [GMSH["GMSH_LIB"], calls[0][5], "base", "1.9"])   # no front token

    def test_one_sigsegv_anywhere_then_a_clean_first_way_is_the_first_ways_own_join(self):
        for act, mark in (("segv", True), ("segvoff", False)):   # R181's one repeat: a crash once may be the host
            with self.subTest(act=act):
                rec, calls, _ = run_join([act, "ok"])
                self.assertEqual((rec["ok"], "word" in rec, rec["join_way"], rec["first_way_rc"],
                                  rec["first_way_cavity_mark"], len(calls)), (True, False, "first", [-11, 0], [mark, False], 2))
                self.assertEqual(calls[0], calls[1])   # the first way again, the same command in a fresh process

    def test_two_sigsegv_in_the_cavitys_mesher_decide_the_front_for_the_model_and_run_no_front_here(self):
        rec, calls, _ = run_join(["segv", "segv"])
        self.assertIsInstance(rec, mesh.FrontDecided)
        self.assertEqual((rec.decision, len(calls)), ({"tag": "base", "first_way_rc": [-11, -11],
                                                       "first_way_cavity_mark": [True, True]}, 2))

    def test_two_sigsegv_of_which_one_left_no_mark_are_join_fault_never_the_front(self):
        for acts in (["segvoff", "segvoff"], ["segv", "segvoff"], ["segvoff", "segv"], ["segvafter", "segvafter"]):
            with self.subTest(acts=acts):   # R185 (2): a SIGSEGV at the import, a read, the write, after the record
                rec, calls, _ = run_join(acts)
                self.assertEqual((rec["ok"], rec.get("word"), rec["join_way"], rec["first_way_rc"], len(calls)),
                                 (False, "JOIN-FAULT", "first", [-11, -11], 2))

    def test_any_other_end_after_a_sigsegv_is_join_fault_never_the_joins_refusal(self):
        for acts in (["segv", "exit137"], ["segv", "abrt"], ["segv", "kill"], ["segv", "check"], ["segv", "norecord"]):
            with self.subTest(acts=acts):
                rec, calls, _ = run_join(acts)
                self.assertEqual((rec["ok"], rec.get("word"), rec["join_way"], len(calls)), (False, "JOIN-FAULT", "first", 2))

    def test_the_fault_rule_is_unchanged_for_every_other_first_end(self):
        for act, word in (("exit137", "JOIN-FAULT"), ("kill", "JOIN-FAULT"), ("abrt", "JOIN-FAULT"),
                          ("norecord", "JOIN-FAULT"), ("check", None)):   # the join's own check: JOIN (a NOT-BUILT)
            with self.subTest(act=act):
                rec, calls, _ = run_join([act])
                self.assertEqual((rec["ok"], rec.get("word"), len(calls), rec["join_way"]), (False, word, 1, "first"))

    def test_a_repeat_that_writes_nothing_never_reads_an_earlier_childs_record(self):
        """R185 (3): the check's ending E17 (a SIGSEGV after its record and mesh, then a repeat that exits 0 writing
        nothing) and an earlier attempt's ok record, mesh and manifest left in the folder: JOIN-FAULT, the files gone."""
        for acts, stale in ((["segvafter", "norecord"], False), (["segv", "norecord"], True), (["norecord"], True)):
            with self.subTest(acts=acts, stale=stale):
                rec, calls, left = run_join(acts, stale=stale)
                self.assertEqual((rec["ok"], rec.get("word"), len(calls)), (False, "JOIN-FAULT", len(acts)))
                self.assertEqual([f for f in left if f.startswith(("join-base", "thick-base"))], [])

    def test_the_models_front_is_one_child_by_the_front_from_the_start_and_any_other_end_a_fault(self):
        rec, calls, _ = run_join(["ok"], front=True)
        self.assertEqual((rec["ok"], "word" in rec, rec["join_way"], rec["first_way_rc"], rec["first_way_cavity_mark"],
                          len(calls)), (True, False, "front", [], [], 1))
        self.assertEqual(calls[0][-1], join.FRONT_FLAG)
        for act in ("segv", "segvoff", "kill", "check", "norecord"):   # the front's own refusal too: never a stored JOIN
            with self.subTest(act=act):
                rec, calls, _ = run_join([act], front=True)
                self.assertEqual((rec["ok"], rec.get("word"), rec["join_way"], len(calls)), (False, "JOIN-FAULT", "front", 1))

    def test_the_build_record_counts_the_signals_of_each_tag_tried(self):
        tried = [{"tag": "base", "join": {"first_way_rc": [0]}}, {"tag": "cr2", "join": {"first_way_rc": [-11, 0]}},
                 {"tag": "cr4", "join": {"first_way_rc": [-11, -11]}}, {"tag": "r", "join": {"first_way_rc": [137]}},
                 {"tag": "one-plane"}]
        self.assertEqual(build.signal_joins(tried), {"cr2": 1, "cr4": 2})
        self.assertEqual(build.signal_joins([{"tag": "base", "join": {"ok": True}}]), {})   # a record before R181

    def test_the_command_line_takes_the_front_token_anywhere_after_the_tag(self):
        s2 = join.SEED_FLAG + "=2"   # the seed way's token SEED_FLAG=N, anywhere after the tag too
        for argv, want in ((["L", "D", "base"], ("L", "D", "base", False)), (["L", "D", "base", "1.9"], ("L", "D", "base",
                            "1.9", False)), (["L", "D", "base", "1.9", join.FRONT_FLAG], ("L", "D", "base", "1.9", True)),
                           (["L", "D", "base", join.FRONT_FLAG], ("L", "D", "base", True))):
            for seed, extra in ((None, []), (2, [s2])):
                with self.subTest(argv=argv + extra), mock.patch.object(join, "main", side_effect=lambda *a, front_first,
                                                                          seed: a + (front_first, seed)):
                    self.assertEqual(join.cli(argv[:3] + extra + argv[3:]), want + (seed,))


if __name__ == "__main__":
    unittest.main()
