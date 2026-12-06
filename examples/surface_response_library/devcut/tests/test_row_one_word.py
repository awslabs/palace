# Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
# SPDX-License-Identifier: Apache-2.0
"""P10BC-R154 (6), PR2: ONE WORD, ONE OWNER. Under the one mode count (the preflight's k_source ONE-COUNT: every K record
160 UNDECIDED) a version-2 plan row's problem names K_cause ONE-COUNT, the entry's word (page 7e's B): the stored problem
IS the plan row's problem, byte for byte; the problem files, their names (the keys) and the version-1 rows do not move;
another k_source's rows stay as they were. A row of before (UNDECIDED) is still written (the writer's rewrite stays)."""
import io
import json
import os
import tempfile
import unittest
from unittest import mock

from devcut import entry, entrycheck, recipe
from devcut.tests import synth_entry as se
from devcut.tests import test_entry_v2 as TV
from keys import plan3d as PL
from keys import problem3d as P3
from keys.tests import synthetic3d as SY
from keys.tests.test_plan3d import population


def plan_files(root, k_source, version):
    pop = population(seed=3, n=10)
    for P in pop if k_source == "ONE-COUNT" else ():  # the one count's records: K 160 UNDECIDED (read_preflight's rule)
        P["K"], P["K_cause"] = 160, "UNDECIDED"
    d = os.path.join(root, "%s-%d" % (k_source, version))
    P3.write_preflight(d, SY.meta(k_source=k_source), pop, SY.tiers(pop))
    with mock.patch("sys.stdout", new_callable=io.StringIO):
        assert PL.main(["--preflight", d, "--out", os.path.join(d, "plan"), "--entry-version", str(version)]) == 0
    got = {}
    for sub in ("problems", "rows"):
        for n in sorted(os.listdir(os.path.join(d, "plan", sub))):
            with open(os.path.join(d, "plan", sub, n), "rb") as f:
                got[sub, n] = f.read()
    return got


class OneWord(unittest.TestCase):
    def test_only_the_version_2_rows_of_a_one_count_plan_move_and_they_name_one_count(self):
        with tempfile.TemporaryDirectory() as t:
            v1, v2 = plan_files(t, "ONE-COUNT", 1), plan_files(t, "ONE-COUNT", 2)
            other = plan_files(t, "K-ON-REACH", 2)
        self.assertEqual(sorted(v1), sorted(v2))  # the same keys: the same file names
        for k in v1:
            if k[0] == "problems":
                self.assertEqual(v2[k], v1[k], k)  # the problem files byte for byte (K_cause UNDECIDED: the page's A)
                self.assertEqual(json.loads(v2[k])["K_cause"], "UNDECIDED")
            else:
                self.assertEqual(json.loads(v2[k])["problem"]["K_cause"], "ONE-COUNT")
                self.assertEqual(json.loads(v1[k])["problem"]["K_cause"], "UNDECIDED")
                entrycheck.problem_record(json.loads(v2[k])["problem"], box=True, one_count=True)
        rows = [json.loads(b)["problem"]["K_cause"] for k, b in other.items() if k[0] == "rows"]
        self.assertTrue(rows and "ONE-COUNT" not in rows)  # another k_source: the rows as before

    def test_the_stored_problem_is_the_plan_row_s_byte_for_byte(self):
        case = TV.Version2("test_the_writers_refusals_by_name")
        case.setUp()
        self.addCleanup(case.tearDown)
        row = dict(se.PLAN_PROBLEM, K_grow=0.25, K_cause=recipe.MODE_COUNT_CAUSE_V2, **TV.BOX)  # a one-count plan's row
        self.assertEqual(case.write(problem=row)[0], "STORED")
        stored = entry.load(os.path.join(case.target, "entry.json"))["problem"]
        self.assertEqual(entrycheck.canon_digest(stored), entrycheck.canon_digest(row))
        self.assertEqual(json.dumps(stored, sort_keys=True), json.dumps(row, sort_keys=True))
        old = TV.Version2("test_the_writers_refusals_by_name")  # a row of before: UNDECIDED, rewritten as before
        old.setUp()
        self.addCleanup(old.tearDown)
        self.assertEqual(old.write()[0], "STORED")
        self.assertEqual(entry.load(os.path.join(old.target, "entry.json"))["problem"]["K_cause"], "ONE-COUNT")
        three = TV.Version2("test_the_writers_refusals_by_name")  # the one word with another count: the row's check
        three.setUp()
        self.addCleanup(three.tearDown)
        with self.assertRaises(entry.InputRefused) as c:
            three.write(problem=dict(row, K=80), raw=True)
        self.assertIn("the plan row's problem", str(c.exception))


if __name__ == "__main__":
    unittest.main()
