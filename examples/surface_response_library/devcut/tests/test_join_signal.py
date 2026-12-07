# Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
# SPDX-License-Identifier: Apache-2.0
"""THE JOIN'S SECOND WAY (ruling P10BC-R181; devcut.mesh.join): a join child that dies by SIGSEGV runs once more in a
fresh process; a second SIGSEGV makes the join by the second way (the cavity by the front from the start, the token
devcut.join.FRONT_FLAG); one SIGSEGV then a clean first way is the first way's join; every other end of the repeat, any
end of the second way but its join, and every other death are JOIN-FAULT; a clean first way runs once. Each child is a
real process (a stand-in that dies by a real signal or writes the join's record), scripted call by call."""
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
if act in ("segv", "abrt", "kill"):
    os.kill(os.getpid(), {"segv": signal.SIGSEGV, "abrt": signal.SIGABRT, "kill": signal.SIGKILL}[act])
if act == "exit137":
    os._exit(137)
if act in ("ok", "check"):
    rec = {"ok": act == "ok", "error": None if act == "ok" else "JoinError('tetrahedra cross z_m = 1')",
           "record": {"z_m": 2.4}}
    with open(os.path.join(d, "join-%s.json" % tag), "w") as f:
        json.dump(rec, f)
'''
GMSH = {"GMSH_LIB": "/pinned/gmsh/lib", "GMSH_LIBPATH": ""}


def run_join(acts):
    """devcut.mesh.join at the tag base with a wall bound, its children the stand-in doing ACTS[i] at call i: the join's
    record and every child's command line as mesh.join_child built it."""
    calls, real = [], subprocess.run

    def run(args, **kw):
        calls.append(list(args))
        return real([sys.executable, "-c", CHILD, args[5], args[6], acts[len(calls) - 1]], **kw)
    with tempfile.TemporaryDirectory() as d, mock.patch.object(mesh.subprocess, "run", side_effect=run):
        return mesh.join(d, "base", GMSH, 1.9), calls


class TestSecondWay(unittest.TestCase):
    def test_a_clean_first_way_runs_once_and_is_stamped_first(self):
        rec, calls = run_join(["ok"])
        self.assertEqual((rec["ok"], "word" in rec, rec["join_way"], rec["first_way_rc"], len(calls)),
                         (True, False, "first", [0], 1))
        self.assertEqual(calls[0][4:], [GMSH["GMSH_LIB"], calls[0][5], "base", "1.9"])   # no second way's token

    def test_one_sigsegv_then_a_clean_first_way_is_the_first_ways_own_join(self):
        rec, calls = run_join(["segv", "ok"])
        self.assertEqual((rec["ok"], "word" in rec, rec["join_way"], rec["first_way_rc"], len(calls)),
                         (True, False, "first", [mesh.JOIN_CRASH_RC, 0], 2))
        self.assertEqual(calls[0], calls[1])   # the first way again, the same command in a fresh process

    def test_two_sigsegv_make_the_join_by_the_second_way_the_front_from_the_start(self):
        rec, calls = run_join(["segv", "segv", "ok"])
        self.assertEqual((rec["ok"], "word" in rec, rec["join_way"], rec["first_way_rc"], len(calls)),
                         (True, False, "front-after-signal", [-11, -11], 3))
        self.assertEqual((calls[0], calls[1], calls[2]), (calls[0], calls[0], calls[0] + [join.FRONT_FLAG]))

    def test_any_other_end_after_a_sigsegv_is_join_fault_never_the_joins_refusal(self):
        for acts in (["segv", "exit137"], ["segv", "abrt"], ["segv", "kill"], ["segv", "check"], ["segv", "norecord"],
                     ["segv", "segv", "segv"], ["segv", "segv", "check"], ["segv", "segv", "kill"],
                     ["segv", "segv", "norecord"]):
            with self.subTest(acts=acts):
                rec, calls = run_join(acts)
                self.assertEqual((rec["ok"], rec.get("word"), len(calls)), (False, "JOIN-FAULT", len(acts)))
                self.assertEqual(rec["join_way"], "front-after-signal" if len(acts) == 3 else "first")

    def test_the_fault_rule_is_unchanged_for_every_other_first_end(self):
        for act, word in (("exit137", "JOIN-FAULT"), ("kill", "JOIN-FAULT"), ("abrt", "JOIN-FAULT"),
                          ("norecord", "JOIN-FAULT"), ("check", None)):   # the join's own check: JOIN (a NOT-BUILT)
            with self.subTest(act=act):
                rec, calls = run_join([act])
                self.assertEqual((rec["ok"], rec.get("word"), len(calls), rec["join_way"]), (False, word, 1, "first"))

    def test_the_build_record_counts_the_signals_of_each_tag_tried(self):
        tried = [{"tag": "base", "join": {"first_way_rc": [0]}}, {"tag": "cr2", "join": {"first_way_rc": [-11, 0]}},
                 {"tag": "cr4", "join": {"first_way_rc": [-11, -11]}}, {"tag": "r", "join": {"first_way_rc": [137]}},
                 {"tag": "one-plane"}]
        self.assertEqual(build.signal_joins(tried), {"cr2": 1, "cr4": 2})
        self.assertEqual(build.signal_joins([{"tag": "base", "join": {"ok": True}}]), {})   # a record before R181

    def test_the_command_line_takes_the_second_ways_token_anywhere_after_the_tag(self):
        for argv, want in ((["L", "D", "base"], ("L", "D", "base", False)), (["L", "D", "base", "1.9"], ("L", "D", "base",
                            "1.9", False)), (["L", "D", "base", "1.9", join.FRONT_FLAG], ("L", "D", "base", "1.9", True)),
                           (["L", "D", "base", join.FRONT_FLAG], ("L", "D", "base", True))):
            with self.subTest(argv=argv), mock.patch.object(join, "main", side_effect=lambda *a, front_first: a + (
                    front_first,)):
                self.assertEqual(join.cli(argv), want)


if __name__ == "__main__":
    unittest.main()
